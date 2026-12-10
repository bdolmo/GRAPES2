"""Frozen-source, single-thread comparison of the GRAPES assembly adapters.

Run from the repository root with ``python3 -m benchmarks.sv.assembly_benchmark``.
Times exclude read loading, BAM recruitment and focal remapping. Simulations
measure exact junction recovery, rather than treating long contigs as correct.
"""

import argparse
import csv
import hashlib
import json
import platform
import random
import shutil
import statistics
import subprocess
from pathlib import Path

import pysam

from modules.utils import atomic_output_path, reverse_complement

REPO = Path(__file__).resolve().parents[2]
FERMI_NAMES = (
    "kthread", "misc", "bseq", "htab", "bfc", "rle", "rope", "mrope",
    "rld0", "unitig", "mag", "bubble", "f_ksw",
)
ASSEMBLY_NAMES = ("Assembly.cpp", "AssemblyOverlap.cpp", "AssemblyFermi.cpp", "Sequence.cpp",
                  "AssemblyLayout.cpp", "AssemblyVotes.cpp")
READ_LENGTH = 150
FLANK_LENGTH = 600
ANCHOR_LENGTH = 30
COUNTS = (500, 2000, 10000)
PROCESS_TIMEOUT_SECONDS = 20
ERROR_RATES = (0.0, 0.01)
SCENARIOS = ("DELINS", "DEL_INV", "MIXED", "REPEAT")
SEED = 41309


def make_truth(scenario, rng):
    """Construct haplotypes and 30-base anchors around every novel junction.

    DEL_INV contains two junctions on one molecule. MIXED combines reference
    and DELINS alleles at equal proportions. REPEAT places a tandem repeat in
    the left flank, away from the novel junction.

    :param scenario: DELINS, DEL_INV, MIXED or REPEAT.
    :type scenario: str
    :param rng: Seeded random generator.
    :type rng: random.Random
    :returns: Haplotype strings and exact junction signatures.
    :rtype: tuple[list[str], list[str]]
    """
    reference = "".join(rng.choices("ACGT", k=2 * FLANK_LENGTH + 300))
    left = reference[:FLANK_LENGTH]
    right = reference[-FLANK_LENGTH:]
    inserted = "".join(rng.choices("ACGT", k=35))
    junctions = []
    if scenario == "DEL_INV":
        inverted = reverse_complement(reference[FLANK_LENGTH + 100:FLANK_LENGTH + 300])
        alternate = f"{left}{inverted}{right}"
        junctions.append(f"{left[-ANCHOR_LENGTH:]}{inverted[:ANCHOR_LENGTH]}")
        junctions.append(f"{inverted[-ANCHOR_LENGTH:]}{right[:ANCHOR_LENGTH]}")
    else:
        if scenario == "REPEAT":
            repeat = "".join(rng.choices("ACGT", k=25))
            left = f"{left[:200]}{repeat * 8}{left[400:]}"
        alternate = f"{left}{inserted}{right}"
        junctions.append(f"{left[-ANCHOR_LENGTH:]}{inserted}{right[:ANCHOR_LENGTH]}")
    haplotypes = [alternate]
    if scenario == "MIXED":
        haplotypes.append(reference)
    result = haplotypes, junctions
    return result


def simulate_reads(haplotypes, junctions, count, error_rate, rng):
    """Sample independent molecules in both orientations with substitution errors.

    :param haplotypes: Alleles sampled at equal fractions.
    :type haplotypes: list[str]
    :param junctions: Exact signatures identifying evidence reads.
    :type junctions: list[str]
    :param count: Number of input reads.
    :type count: int
    :param error_rate: Independent substitution probability per base.
    :type error_rate: float
    :param rng: Seeded random generator.
    :type rng: random.Random
    :returns: Fragment, evidence flag and sequence tuples.
    :rtype: list[tuple[str, int, str]]
    """
    reads = []
    for read_index in range(count):
        haplotype = haplotypes[read_index % len(haplotypes)]
        start = rng.randrange(len(haplotype) - READ_LENGTH + 1)
        sequence = haplotype[start:start + READ_LENGTH]
        evidence = 0
        for junction in junctions:
            if junction in sequence:
                evidence = 1
        bases = list(sequence)
        for position, base in enumerate(bases):
            if rng.random() < error_rate:
                alternatives = "ACGT".replace(base, "")
                bases[position] = rng.choice(alternatives)
        sequence = "".join(bases)
        if rng.randrange(2) == 1:
            sequence = reverse_complement(sequence)
        reads.append((f"fragment{read_index}", evidence, sequence))
    return reads


def write_reads(path, reads):
    """Publish the common input TSV consumed by every implementation.

    :param path: Destination TSV.
    :type path: pathlib.Path
    :param reads: Fragment, evidence and sequence tuples.
    :type reads: list[tuple[str, int, str]]
    :returns: None.
    :rtype: None
    """
    with (
        atomic_output_path(path) as temporary_path,
        open(temporary_path, "w") as handle,
    ):
        for fragment, evidence, sequence in reads:
            handle.write(f"{fragment}\t{evidence}\t{sequence}\n")


def freeze_sources(source, destination):
    """Copy source files and hash them before any measured run starts.

    :param source: Caller source directory, containing AssemblyOverlap.cpp.
    :type source: pathlib.Path
    :param destination: Previously absent frozen source directory.
    :type destination: pathlib.Path
    :returns: File-to-SHA256 mapping.
    :rtype: dict[str, str]
    """
    shutil.copytree(source, destination)
    hashes = {}
    for path in sorted(destination.glob("*")):
        if path.is_file():
            hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return hashes


def build_driver(source, fermi, driver, output, profile=False):
    """Compile an isolated executable with the production optimization flags.

    :param source: Frozen caller sources.
    :type source: pathlib.Path
    :param fermi: Frozen bundled fermi-lite source directory.
    :type fermi: pathlib.Path
    :param driver: Frozen measurement harness.
    :type driver: pathlib.Path
    :param output: Build directory.
    :type output: pathlib.Path
    :param profile: Add gprof instrumentation to both C and C++ sources.
    :type profile: bool
    :returns: Executable path and exact compiler commands.
    :rtype: tuple[pathlib.Path, list[list[str]]]
    """
    output.mkdir(parents=True, exist_ok=True)
    commands = []
    objects = []
    for name in FERMI_NAMES:
        object_path = output / f"{name}.o"
        command = ["gcc", "-O2", "-w", "-fcommon", "-g"]
        if profile:
            command.append("-pg")
        command.extend(["-c", str(fermi / f"{name}.c"), "-o", str(object_path)])
        subprocess.run(command, check=True, capture_output=True, text=True)
        commands.append(command)
        objects.append(str(object_path))
    executable = output / "assembly_driver"
    command = ["g++", "-O3", "-g", "-Wall", "-Wextra", "-std=c++17"]
    if profile:
        command.append("-pg")
    config_text = (source / "Config.h").read_text()
    if "assemblyMaxMismatches" in config_text:
        command.append("-DASSEMBLY_LAYOUT")
    command.extend([f"-I{source}", f"-I{fermi}", str(driver)])
    for name in ASSEMBLY_NAMES:
        if (source / name).is_file():
            command.append(str(source / name))
    command.extend(objects)
    command.extend(["-lz", "-lm", "-lpthread", "-o", str(executable)])
    subprocess.run(command, check=True, capture_output=True, text=True)
    commands.append(command)
    result = executable, commands
    return result


def evaluate_contigs(path, haplotypes, junctions):
    """Count exact recovered junctions and contigs inconsistent with any truth allele.

    Non-exact contigs can represent residual sequencing errors as well as
    incorrect joins; this metric does not classify them as false SV calls.

    :param path: Driver contig TSV.
    :type path: pathlib.Path
    :param haplotypes: Truth alleles; empty for real BAM inputs.
    :type haplotypes: list[str]
    :param junctions: Exact 30-base-flanked novel junction signatures.
    :type junctions: list[str]
    :returns: Junction recovery, longest contig and non-exact contig counts.
    :rtype: dict[str, int or None]
    """
    contigs = []
    with open(path) as handle:
        for line in handle:
            sequence = line.rstrip().split("\t")[2]
            contigs.append(sequence)
            contigs.append(reverse_complement(sequence))
    recovered = 0
    for junction in junctions:
        for sequence in contigs:
            if junction in sequence:
                recovered += 1
                break
    longest = 0
    longest_exact = 0
    non_exact = 0
    for sequence in contigs[::2]:
        longest = max(longest, len(sequence))
        if not haplotypes:
            continue
        matches = False
        reverse = reverse_complement(sequence)
        for haplotype in haplotypes:
            if sequence in haplotype:
                matches = True
                break
            if reverse in haplotype:
                matches = True
                break
        if not matches:
            non_exact += 1
        else:
            longest_exact = max(longest_exact, len(sequence))
    metrics = {"junctions_recovered": recovered, "junctions_total": len(junctions),
               "longest_contig": longest, "non_exact_contigs": non_exact,
               "longest_exact_contig": longest_exact, "both_junctions_phased": None}
    if len(junctions) > 1:
        haplotype = haplotypes[0]
        first = haplotype.index(junctions[0])
        last = haplotype.index(junctions[-1]) + len(junctions[-1])
        signature = haplotype[first:last]
        metrics["both_junctions_phased"] = 0
        for sequence in contigs:
            if signature in sequence:
                metrics["both_junctions_phased"] = 1
                break
    if not haplotypes:
        metrics["junctions_recovered"] = None
        metrics["junctions_total"] = None
        metrics["non_exact_contigs"] = None
        metrics["longest_exact_contig"] = None
    return metrics


def run_case(executable, assembler, input_path, output_prefix, repeats):
    """Measure three separate processes and retain every timing and RSS value.

    :param executable: Frozen assembly harness.
    :type executable: pathlib.Path
    :param assembler: overlap or fermi.
    :type assembler: str
    :param input_path: Common reads TSV.
    :type input_path: pathlib.Path
    :param output_prefix: Prefix for per-process contig outputs.
    :type output_prefix: pathlib.Path
    :param repeats: Calls inside each timed process.
    :type repeats: int
    :returns: Median time, peak RSS, raw measurements and last contig output.
    :rtype: tuple[dict, pathlib.Path]
    """
    times = []
    memory = []
    for trial in range(3):
        prefix = Path(f"{output_prefix}.{trial}")
        command = ["timeout", str(PROCESS_TIMEOUT_SECONDS), str(executable), str(input_path),
                   assembler, str(repeats), str(prefix)]
        completed = subprocess.run(command, capture_output=True, text=True)
        if completed.returncode == 124:
            metrics = {"median_ms": None, "peak_rss_kib": None, "times_ms": times,
                       "rss_kib": memory, "contigs": None, "status": "TIMEOUT",
                       "process_timeout_seconds": PROCESS_TIMEOUT_SECONDS}
            result = metrics, None
            return result
        completed.check_returncode()
        fields = completed.stdout.strip().split("\t")
        times.append(float(fields[0]))
        memory.append(int(fields[1]))
    metrics = {"status": "OK", "median_ms": statistics.median(times), "peak_rss_kib": max(memory),
               "times_ms": times, "rss_kib": memory, "contigs": int(fields[2])}
    result = metrics, Path(f"{prefix}.contigs.tsv")
    return result


def extract_bam_reads(bam_path, region):
    """Recruit primary mapped reads from one region as an assembly-only real example.

    All retained reads are marked as evidence for this workload comparison;
    this is not a measurement of candidate discovery or SV sensitivity.

    :param bam_path: Indexed coordinate-sorted input BAM.
    :type bam_path: pathlib.Path
    :param region: Samtools-style region.
    :type region: str
    :returns: Fragment, evidence and sequence tuples.
    :rtype: list[tuple[str, int, str]]
    """
    reads = []
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(region=region):
            if read.is_secondary:
                continue
            if read.is_supplementary:
                continue
            if read.is_duplicate:
                continue
            if read.is_unmapped:
                continue
            if read.mapping_quality < 20:
                continue
            if not read.query_sequence:
                continue
            reads.append((read.query_name, 1, read.query_sequence))
    return reads


def main():
    """Freeze, compile and evaluate all requested implementations on identical reads.

    :returns: None.
    :rtype: None
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="append", required=True, help="NAME=caller/src")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--bam", type=Path)
    parser.add_argument("--region", default="chr17:78079070-78080270")
    arguments = parser.parse_args()
    if arguments.output.exists():
        raise FileExistsError(arguments.output)
    if arguments.repeats < 1:
        raise ValueError("--repeats must be positive")
    arguments.output.mkdir(parents=True)
    code = arguments.output / "code"
    code.mkdir()
    fermi = code / "fermi"
    shutil.copytree(REPO / "bin/SeqLib/fermi-lite", fermi,
                    ignore=shutil.ignore_patterns("*.o", "*.a", "fml-asm", ".git"))
    driver = code / "assembly_driver.cpp"
    shutil.copy2(Path(__file__).with_name(driver.name), driver)
    shutil.copy2(Path(__file__), code / Path(__file__).name)
    shutil.copy2(REPO / "modules/utils.py", code / "utils.py")
    manifest = {"seed": SEED, "platform": platform.platform(), "sources": {},
                "commands": {}, "read_length": READ_LENGTH, "repeats": arguments.repeats,
                "scope": "assembly only, one thread; fermi is the GRAPES adapter without EC; "
                         "fermi_ec is raw bundled fermi-lite with EC, without GRAPES support filtering",
                "process_timeout_seconds": PROCESS_TIMEOUT_SECONDS}
    executables = {}
    for specification in arguments.source:
        name, source_text = specification.split("=", 1)
        if not name.replace("_", "").isalnum():
            raise ValueError("Source names must be alphanumeric, with optional underscores")
        if name in executables:
            raise ValueError(f"Repeated source name: {name}")
        source = code / name
        manifest["sources"][name] = freeze_sources(Path(source_text), source)
        executable, commands = build_driver(source, fermi, driver, arguments.output / f"build_{name}")
        manifest["commands"][name] = commands
        executables[name] = executable
    inputs = arguments.output / "work/simulated/reads"
    calls = arguments.output / "work/simulated/calls"
    inputs.mkdir(parents=True)
    calls.mkdir(parents=True)
    cases = []
    for scenario in SCENARIOS:
        for error_rate in ERROR_RATES:
            for count in COUNTS:
                name = f"{scenario}_{count}_{error_rate:g}"
                rng = random.Random(f"{SEED}-{name}")
                haplotypes, junctions = make_truth(scenario, rng)
                reads = simulate_reads(haplotypes, junctions, count, error_rate, rng)
                input_path = inputs / f"{name}.tsv"
                write_reads(input_path, reads)
                cases.append({"case": name, "reads": count, "error_rate": error_rate,
                              "input": str(input_path), "haplotypes": haplotypes,
                              "junctions": junctions, "output": str(calls)})
    if arguments.bam:
        raw_inputs = arguments.output / "work/raw/reads"
        raw_calls = arguments.output / "work/raw/calls"
        raw_inputs.mkdir(parents=True)
        raw_calls.mkdir(parents=True)
        reads = extract_bam_reads(arguments.bam, arguments.region)
        input_path = raw_inputs / "bam.tsv"
        write_reads(input_path, reads)
        cases.append({"case": "real_bam", "reads": len(reads), "error_rate": "NA",
                      "input": str(input_path), "haplotypes": [], "junctions": [],
                      "output": str(raw_calls)})
        manifest["bam"] = str(arguments.bam.resolve())
        manifest["region"] = arguments.region
    rows = []
    for case in cases:
        fermi_source = None
        corrected_fermi_done = False
        for name, executable in executables.items():
            for assembler in ("overlap", "fermi", "fermi_ec"):
                if assembler == "fermi_ec":
                    if corrected_fermi_done:
                        continue
                    corrected_fermi_done = True
                if assembler == "fermi":
                    source_hash = manifest["sources"][name]["AssemblyFermi.cpp"]
                    if source_hash == fermi_source:
                        continue
                    fermi_source = source_hash
                prefix = Path(case["output"]) / f"{case['case']}.{name}.{assembler}"
                metrics, contigs_path = run_case(executable, assembler, case["input"], prefix,
                                                arguments.repeats)
                if contigs_path is not None:
                    metrics.update(evaluate_contigs(contigs_path, case["haplotypes"], case["junctions"]))
                metrics.update({"case": case["case"], "implementation": name, "assembler": assembler,
                                "reads": case["reads"], "error_rate": case["error_rate"]})
                rows.append(metrics)
                print(f"{case['case']} {name} {assembler}: {metrics}", flush=True)
    manifest_path = arguments.output / "manifest.json"
    results_path = arguments.output / "results.json"
    truth_path = arguments.output / "truth.json"
    table_path = arguments.output / "summary.tsv"
    columns = ("case", "implementation", "assembler", "reads", "error_rate", "status", "median_ms",
               "peak_rss_kib", "contigs", "longest_contig", "junctions_recovered",
               "junctions_total", "non_exact_contigs", "longest_exact_contig", "both_junctions_phased")
    with (
        atomic_output_path(manifest_path) as manifest_temporary,
        atomic_output_path(results_path) as results_temporary,
        atomic_output_path(truth_path) as truth_temporary,
        atomic_output_path(table_path) as table_temporary,
        open(manifest_temporary, "w") as manifest_handle,
        open(results_temporary, "w") as results_handle,
        open(truth_temporary, "w") as truth_handle,
        open(table_temporary, "w") as table_handle,
    ):
        json.dump(manifest, manifest_handle, indent=2)
        json.dump(rows, results_handle, indent=2)
        json.dump(cases, truth_handle, indent=2)
        writer = csv.DictWriter(table_handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
