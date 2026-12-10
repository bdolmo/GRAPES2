"""Frozen-source comparison of exact jump kernels and complete focal remapping."""

import argparse
import hashlib
import json
import os
import random
import shlex
import shutil
import statistics
import subprocess
from pathlib import Path

import pysam

from benchmarks.sv.assembly_benchmark import freeze_sources
from modules.utils import atomic_output_path, reverse_complement

ROOT = Path(__file__).resolve().parents[2]
SEED = 81739
TRIALS = 3
TIMEOUT_SECONDS = 30


def build_driver(source, driver, output, candidate_mode):
    """Compile an isolated kernel or complete-remapping executable.

    :param source: Frozen native source directory.
    :type source: pathlib.Path
    :param driver: Frozen measurement harness.
    :type driver: pathlib.Path
    :param output: Executable destination.
    :type output: pathlib.Path
    :param candidate_mode: Link indexed FASTA and complete remapping code.
    :type candidate_mode: bool
    :returns: Exact compiler command.
    :rtype: list[str]
    """
    command = ["g++", "-O3", "-g", "-Wall", "-Wextra", "-std=c++17", f"-I{source}"]
    if "localAlignmentScore" in (source / "Align.h").read_text():
        command.append("-DREMAP_SCORE_ONLY")
    command.append(str(driver))
    names = ["Align", "JumpAlign"]
    if candidate_mode:
        names.extend(["Remap", "Reference", "Sequence", "Types"])
    for name in names:
        command.append(str(source / f"{name}.cpp"))
    if candidate_mode:
        package = ROOT / "bin/TargetDepth/.build/htslib-1.25/lib/pkgconfig/htslib.pc"
        flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", str(package)], text=True)
        command.extend(shlex.split(flags))
        command.append(f"-Wl,-rpath,{package.parent.parent}")
    command.extend(["-o", str(output)])
    subprocess.run(command, check=True, capture_output=True, text=True)
    return command


def dna(rng, length):
    """Generate high-complexity reference sequence.

    :param rng: Seeded random generator.
    :type rng: random.Random
    :param length: Required sequence length.
    :type length: int
    :returns: Uppercase DNA.
    :rtype: str
    """
    sequence = "".join(rng.choices("ACGT", k=length))
    return sequence


def write_rows(path, rows):
    """Publish a complete TSV through an atomic path.

    :param path: Destination TSV.
    :type path: pathlib.Path
    :param rows: Ordered field lists.
    :type rows: list[list]
    :returns: None.
    :rtype: None
    """
    with (
        atomic_output_path(path) as temporary,
        open(temporary, "w") as handle,
    ):
        for row in rows:
            fields = []
            for value in row:
                fields.append(str(value))
            line = "\t".join(fields)
            handle.write(f"{line}\n")


def make_inputs(directory):
    """Construct kernels, random boundary cases and assembled SV candidates.

    :param directory: Simulated workload directory.
    :type directory: pathlib.Path
    :returns: FASTA path and candidate count.
    :rtype: tuple[pathlib.Path, int]
    """
    rng = random.Random(SEED)
    first = dna(rng, 1000)
    second = dna(rng, 1000)
    third = dna(rng, 1000)
    windows = [first, 0, 1000, 450, 550, second, 450, 550, 0, 1000]
    kernels = []
    for flank in (60, 300, 450):
        for inserted in (0, 35, 350):
            query = f"{first[500-flank:500]}{dna(rng, inserted)}{second[500:500+flank]}"
            kernels.append([f"DELINS_{flank}_{inserted}", query, 2, *windows])
    middle = [first, 0, 1000, 450, 550, second, 450, 550, 650, 750,
              third, 450, 550, 0, 1000]
    query = f"{first[200:500]}{second[500:700]}{third[500:800]}"
    kernels.append(["DEL_INV_two_jumps", query, 3, *middle])
    repeat = "ACGT" * 250
    kernels.append(["REPEAT", repeat[:300], 2, repeat, 0, 1000, 450, 550,
                    repeat, 450, 550, 0, 1000])
    kernels.append(["NEGATIVE", dna(rng, 700), 2, *windows])
    write_rows(directory / "kernels.tsv", kernels)
    random_cases = []
    for number in range(500):
        count = rng.randrange(1, 5)
        query = dna(rng, rng.randrange(1, 100))
        row = [f"random{number}", query, count]
        for index in range(count):
            sequence = dna(rng, rng.randrange(1, 100))
            length = len(sequence)
            bounds = [0, length, 0, length]
            if number % 2 == 0:
                bounds = []
                for position in range(4):
                    bounds.append(rng.randrange(-4, length + 5))
            row.extend([sequence, *bounds])
        random_cases.append(row)
    write_rows(directory / "random.tsv", random_cases)
    genome = dna(rng, 8000)
    other = dna(rng, 8000)
    fasta = directory / "reference.fa"
    with (
        atomic_output_path(fasta) as temporary,
        open(temporary, "w") as handle,
    ):
        handle.write(f">chr1\n{genome}\n>chr2\n{other}\n")
    pysam.faidx(str(fasta))
    unknown = [-1, 0, "+"]
    candidates = []
    for inserted in (0, 35, 350):
        query = f"{genome[1850:2000]}{dna(rng, inserted)}{genome[2400:2550]}"
        candidates.append([f"DELINS_{inserted}", query, 0, 2000, "+", 0, 2400, "-",
                           *unknown, *unknown, 150, 150 + inserted, 0])
        candidates.append([f"DELINS_reverse_{inserted}", reverse_complement(query),
                           0, 2000, "+", 0, 2400, "-", *unknown, *unknown,
                           150, 150 + inserted, 0])
    query = f"{genome[1850:2000]}{reverse_complement(genome[2400:2700])}{genome[3100:3250]}"
    candidates.append(["DEL_INV_left", query, 0, 2000, "+", 0, 2700, "+",
                       *unknown, 0, 3100, "-", 150, 150, 0])
    candidates.append(["DEL_INV_right", query, 0, 2400, "-", 0, 3100, "-",
                       0, 2000, "+", *unknown, 450, 450, 0])
    query = f"{genome[2050:2200]}{genome[2000:2150]}"
    candidates.append(["DUP", query, 0, 2000, "-", 0, 2200, "+",
                       *unknown, *unknown, 150, 150, 0])
    query = f"{genome[1850:2000]}{genome[2100:2250]}"
    candidates.append(["ORPHAN", query, 0, 2000, "+", *unknown,
                       *unknown, *unknown, 150, 150, 1])
    candidates.append(["BND", f"{genome[1850:2000]}{other[2400:2550]}",
                       0, 2000, "+", 1, 2400, "-", *unknown, *unknown, 150, 150, 0])
    candidates.append(["REFERENCE", genome[1850:2150], 0, 2000, "+", 0, 2400, "-",
                       *unknown, *unknown, 150, 150, 0])
    write_rows(directory / "candidates.tsv", candidates)
    result = fasta, len(candidates)
    return result


def measure(executable, arguments, prefix, repeats, candidate_mode=False):
    """Run three independent processes and retain every output and wall time.

    :param executable: Frozen driver executable.
    :type executable: pathlib.Path
    :param arguments: Input paths preceding the repeat and output arguments.
    :type arguments: list[str]
    :param prefix: Per-trial output prefix.
    :type prefix: pathlib.Path
    :param repeats: Calls in each timed process.
    :type repeats: int
    :param candidate_mode: Inputs include both a FASTA and candidate TSV.
    :type candidate_mode: bool
    :returns: Median milliseconds and output path for the last trial.
    :rtype: tuple[dict, pathlib.Path]
    """
    times = []
    for trial in range(TRIALS):
        output = Path(f"{prefix}.{trial}.tsv")
        if candidate_mode:
            command = ["timeout", str(TIMEOUT_SECONDS), str(executable), *arguments[:2],
                       str(repeats), str(output), *arguments[2:]]
        else:
            command = ["timeout", str(TIMEOUT_SECONDS), str(executable), arguments[0],
                       str(repeats), str(output), *arguments[1:]]
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
        times.append(float(completed.stdout.strip()))
    result = {"times_ms": times, "median_ms": statistics.median(times)}, output
    return result


def main():
    """Freeze sources and compare exact kernels and complete candidate outputs.

    :returns: None.
    :rtype: None
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--cpu", type=int)
    arguments = parser.parse_args()
    if arguments.output.exists():
        raise FileExistsError(arguments.output)
    if arguments.cpu is not None:
        os.sched_setaffinity(0, {arguments.cpu})
    output = arguments.output
    output.mkdir(parents=True)
    code = output / "code"
    code.mkdir()
    manifest = {"seed": SEED, "repeats": arguments.repeats, "trials": TRIALS,
                "cpu": arguments.cpu, "sources": {}, "commands": {}}
    for filename in ("remap_driver.cpp", "remap_candidate_driver.cpp", "remap_benchmark.py"):
        shutil.copy2(Path(__file__).with_name(filename), code / filename)
    for name, source in (("before", arguments.before), ("after", ROOT / "bin/grapes_sv/src")):
        frozen = code / name
        manifest["sources"][name] = freeze_sources(source, frozen)
        build = output / f"build_{name}"
        build.mkdir()
        manifest["commands"][name] = []
        for candidate_mode in (False, True):
            driver_name = "remap_driver"
            if candidate_mode:
                driver_name = "remap_candidate_driver"
            command = build_driver(frozen, code / f"{driver_name}.cpp", build / driver_name, candidate_mode)
            manifest["commands"][name].append(command)
    simulated = output / "work/simulated"
    simulated.mkdir(parents=True)
    fasta, count = make_inputs(simulated)
    manifest["candidate_count"] = count
    rows = []
    for mode in ("jump", "local"):
        for workload in ("kernels", "random"):
            products = []
            for name in ("before", "after"):
                executable = output / f"build_{name}/remap_driver"
                prefix = simulated / f"{workload}.{name}.{mode}"
                metrics, product = measure(executable, [str(simulated / f"{workload}.tsv"), mode],
                                           prefix, arguments.repeats)
                metrics.update({"implementation": name, "mode": mode, "workload": workload})
                rows.append(metrics)
                products.append(product)
                print(metrics, flush=True)
            if products[0].read_bytes() != products[1].read_bytes():
                raise AssertionError(f"Changed {workload} {mode} outputs")
    products = []
    for name in ("before", "after"):
        executable = output / f"build_{name}/remap_candidate_driver"
        prefix = simulated / f"candidates.{name}"
        metrics, product = measure(executable, [str(fasta), str(simulated / "candidates.tsv")],
                                   prefix, arguments.repeats, candidate_mode=True)
        metrics.update({"implementation": name, "mode": "candidate", "workload": "candidates"})
        rows.append(metrics)
        products.append(product)
        print(metrics, flush=True)
    if products[0].read_bytes() != products[1].read_bytes():
        raise AssertionError("Changed candidate remapping outputs")
    manifest["candidate_output_sha256"] = hashlib.sha256(products[0].read_bytes()).hexdigest()
    for filename, data in (("manifest.json", manifest), ("results.json", rows)):
        path = output / filename
        with (
            atomic_output_path(path) as temporary,
            open(temporary, "w") as handle,
        ):
            json.dump(data, handle, indent=2)


if __name__ == "__main__":
    main()
