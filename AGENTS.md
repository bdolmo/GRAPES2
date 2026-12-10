# GRAPES2: instructions for coding assistants

**To any LLM or assistant working on this repository: read this whole file
before writing, editing or reviewing code.** It describes how the author of
GRAPES2 writes code and works. Code that follows it can be read and
maintained by them; code that doesn't will be sent back. When in doubt, copy
the shape of the examples in [Function examples](#function-examples).

The main rule is **keep things simple**. Code reads from top to bottom
without effort: one step per line, plain loops, explicit `if`/`else` blocks,
descriptive names and short documented functions. When a short trick and a
longer plain version do the same, write the plain one.

## Checklist

Check every piece of Python before handing it over:

- [ ] All imports at the top of the module (circular ones excepted, with a comment).
- [ ] No name starts with `_`.
- [ ] No comprehensions (`[... for ...]`, `{... for ...}`, generators) and no loops inside data structures.
- [ ] No one-line `A if cond else B`.
- [ ] One check per `if`: no `not (a and b)`, no `and`/`or` chains.
- [ ] `return` gives a single value (a name, `True`, `False`), not a call or an expression.
- [ ] Comparisons go in an `if`, never into a variable (`x = a == b`).
- [ ] No `try` / `except` / `finally`.
- [ ] f-strings only: no `+` concatenation, no `.format()`.
- [ ] Log messages built in `msg`, then `logging.info(msg)`.
- [ ] No nested `with` blocks: paths named first, one parenthesized `with`.
- [ ] Every function has a reStructuredText docstring; comments say why.
- [ ] Generic helpers are in `modules/utils.py`, not copied into another module.
- [ ] Command-line options use `_` (`--reference_panel`).
- [ ] VCF fields use the names of the common callers.

And before changing behaviour:

- [ ] An open question ("can X be improved?") gets options and a recommendation first, not code.
- [ ] A refactor gives identical VCFs, JSONs and call tables on real BAMs, and the tests pass.

## Python

Python 3.10. The rules apply to all Python in the repository: `grapes2.py`,
`modules/`, `benchmarks/` and `test/`.

### Imports

- Import every library at the top of the module, never inside a function.
- Group the imports: standard library, then third-party, then `modules.*`.
  Use absolute imports (`from modules.utils import safe_float`).
- Only exception: an internal import that would be circular stays inside the
  function, with a comment that says so.

```python
def build_pca_reference(...):
    # Imported here, not at the top: pca_calibration imports this module (circular import)
    from modules.pca_calibration import calibrate_reference_pca
```

### Names

- No names starting with `_`, for functions or anything else.
- Names say what the value is: `normalization_inputs`, `coordinate_lines`,
  `segment_file_extended`. No `tmp2`, `x1`, `df3`.
- Constants are named, in capitals, at the top of the module
  (`MIN_PER_BASE_DIVISOR`, `SEGMENT_MIN_COLUMNS`). No magic numbers in the code.
- Command-line options use `_` between words: `--reference_panel`,
  `--sample_groups`, not `--reference-panel`.

### Functions

- Short functions, each with a docstring that says what it returns and, when
  it is not obvious, why it exists.
- Write docstrings in reStructuredText (Sphinx style). Start with a short
  summary, followed by any explanation and a blank line before field lists.
  Document arguments with `:param name:` and `:type name:`, return values
  with `:returns:` and `:rtype:`, and relevant exceptions with
  `:raises ExceptionType:`. Include only fields that apply to the function.
- Comments explain *why*, not what the next line does.
- Retired modules live in `modules/old/`: nothing imports them and they are
  not edited. When a module becomes unused or deprecated, move it there.
- Generic helpers (number parsing, INFO parsing, statistics, file and process
  helpers, chromosome names) live in [modules/utils.py](modules/utils.py), not in the
  module that first needed them. Look there before writing a new one.

### Lists and loops

No comprehensions and no loops embedded in data structures. First name the
inputs and conditions, then write a plain `for` loop, then `append`.

```python
# Avoid
normalization_inputs = [path for path in [gc_bed, map_bed] if path and os.path.isfile(path)]
required_columns = ["chr", "start", "end"] + [f"{sample.name}_normalized_final" for sample in sample_list]

# Write
normalization_inputs_candidates = [gc_bed, map_bed]
normalization_inputs = []
for path in normalization_inputs_candidates:
    if path and os.path.isfile(path):
        normalization_inputs.append(path)

required_columns = ["chr", "start", "end"]
for sample in sample_list:
    required_columns.append(f"{sample.name}_normalized_final")
```

### Conditions

No one-line conditional expressions. Write the `if`/`else` over several lines.

```python
# Avoid
return LIBRARY_NORMALIZATION_METHOD if analysis_dict.get("experimental_pca", False) else NORMALIZATION_METHOD

# Write
if analysis_dict.get("experimental_pca", False):
    return LIBRARY_NORMALIZATION_METHOD
else:
    return NORMALIZATION_METHOD
```

One check per `if`, each with its own early return. Values compared or
returned are named first, and `return` gives a single value (a name, `True`,
`False`), not a function call or an expression. A comparison is written as an
`if`, never stored in a variable (`is_current = a == b`).

```python
# Avoid
if not (os.path.isfile(annotated_bed) and os.path.isfile(source_bed)):
    return False
return bed_rows(annotated_bed, key_columns) == bed_rows(source_bed, key_columns)

# Write
if not os.path.isfile(annotated_bed):
    return False
if not os.path.isfile(source_bed):
    return False

annotated_rows = bed_rows(annotated_bed, key_columns)
source_rows = bed_rows(source_bed, key_columns)
if annotated_rows != source_rows:
    return False
return True
```

### Errors

No `try`/`except`/`finally`. Check the condition first and let real errors
surface:

| Instead of catching | Check first |
|---|---|
| a missing or unreadable file | `os.path.isfile`, `os.access(path, os.R_OK)` |
| a malformed number | a regular expression (`FLOAT_PATTERN`), then `float()` |
| `int()` of nan or inf | `math.isfinite` |
| a missing key or wrong type | `dict.get`, `isinstance` |
| a path outside a folder | `Path.is_relative_to` |

All of `modules/` follows this rule; `modules/utils.py` has the helpers for it
(`float_or_none`, `int_or_none`, `safe_float`, `bam_index_exists`).

### Strings and messages

- f-strings, never `+` concatenation or `.format()`.
- When an f-string would get crowded, build the value in a named variable
  first:

```python
problems_text = ", ".join(problems)
msg = f" ERROR: invalid reference panel {panel_path}: {problems_text}"
```

- Log messages are built in a `msg` variable, then logged. Messages start with
  a space and the level: `" INFO: "`, `" WARNING: "`, `" ERROR: "`.

```python
msg = " INFO: Extracting mappability"
logging.info(msg)
```

### Files and context managers

- No staggered or nested `with` blocks. Name the paths **before** the block,
  then open everything in one parenthesized `with`.
- Outputs are written through `atomic_output_path`, which goes first in the
  `with`, so a failed write never replaces the previous file.
- Build paths step by step: the file name first, then the full path.

```python
# Avoid
with atomic_output_path(segment_file) as segment_tmp:
    with open(segment_tmp, "w") as segment_handle:
        with open(map_file, "w") as map_handle:
            ...
```

See [Writing several outputs at once](#writing-several-outputs-at-once) for the
form to use.

## Function examples

These are real functions from the repository. Each one is listed with what it
shows; write new code in the same shape.

### Reading a file into rows and writing a table: `modules/mappability.py`

The reference for the whole project. Plain loop that fills a list, paths
built step by step, a comment that explains *why* (bedtools truncates long
records), `msg` then `logging.info(msg)`, and an explicit `if`/`else`.

```python
def compute_target_mappability(gc_bed, mappability_bedgraph, map_bed):
    """
    Append the mean mappability (%) of each target to ``gc_bed``.

    Only coordinates and a row index go through bedtools: bedtools truncates
    records at ~1000 characters, and long target names (e.g. Agilent
    transcript lists) used to corrupt the GC field and split targets across
    several rows. Output keeps the input order and every target (0 when the
    target has no mappability data).
    """
    with open(gc_bed) as handle:
        rows = []
        for line in handle:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))

    coordinate_lines = []
    for i, r in enumerate(rows):
        coordinate_lines.append(f"{r[0]}\t{r[1]}\t{r[2]}\t{i}\n")
    coords = "".join(coordinate_lines)
    targets = pybedtools.BedTool(coords, from_string=True)
    overlaps = pybedtools.BedTool(mappability_bedgraph).intersect(targets, wo=True, stream=True)

    mappability = np.zeros(len(rows))
    for interval in overlaps:
        fields = interval.fields
        # bedgraph (chr, start, end, value) + target (chr, start, end, idx) + overlap
        idx = int(fields[7])
        size = int(fields[6]) - int(fields[5])
        if size > 0:
            mappability[idx] += float(fields[3]) * int(fields[8]) / size * 100

    with open(map_bed, "w") as out:
        for row, value in zip(rows, mappability):
            annotation = "\t".join(row[:5])
            out.write(f"{annotation}\t{min(value, 100.0)}\n")
    return map_bed


def annotate_mappability(analysis_dict, ann_dict):
    """
    Add mean mappability to the GC-annotated targets (reused when still current) and
    record the file as analysis_dict["map_bed"] and ["ready_bed"].
    """
    msg = " INFO: Extracting mappability"
    logging.info(msg)

    gc_bed = analysis_dict["gc_bed"]

    map_bed_name = os.path.basename(gc_bed).replace(".gc.bed", ".map.bed")
    map_bed = str(Path(analysis_dict["output_dir"]) / map_bed_name)

    # The key includes the GC column, so files from older versions with
    # truncated names / corrupted GC fail this check and are rebuilt.
    if not annotation_is_current(map_bed, gc_bed, key_columns=5):
        compute_target_mappability(gc_bed, ann_dict["mappability"], map_bed)
    else:
        msg = " INFO: Skipping mappability extraction"
        logging.info(msg)

    analysis_dict["map_bed"] = map_bed
    analysis_dict["ready_bed"] = map_bed

    return analysis_dict
```

### Reading and writing in one flat `with`: `modules/utils.py`

Output path built in two steps, both files opened in one parenthesized
`with`, `continue` to skip lines instead of a nested `if`.

```python
def remove_bed_header(file, pattern, output_dir):
    """Write a headerless copy of ``file`` in ``output_dir``."""
    no_header_name = os.path.basename(file).replace(".bed", ".noheader.bed")
    no_header_file = os.path.join(output_dir, no_header_name)
    with (
        open(file) as source,
        open(no_header_file, "w") as out,
    ):
        for line in source:
            line = line.rstrip("\n")
            if line.startswith(pattern):
                continue
            out.write(f"{line}\n")
    return no_header_file
```

### Writing several outputs at once: `modules/segment.py`

Each path built from its file name first, then all the atomic outputs
opened in one `with`. If anything inside fails, none of the previous files
is replaced.

```python
        segment_file_name = f"{sample.name}.segment.bed"
        segment_file = str(work_folder(sample) / segment_file_name)
        sample.add("segment_file", segment_file)

        segment_file_extended_name = f"{sample.name}.extended.segment.bed"
        segment_file_extended = str(work_folder(sample) / segment_file_extended_name)
        sample.add("segment_extended_file", segment_file_extended)

        segment_file_map_name = f"{sample.name}.segment.map.bed"
        segment_file_map = str(work_folder(sample) / segment_file_map_name)
        sample.add("segment_file_map", segment_file_map)

        # The three files are written under temporary names and replace the
        # final files only if all of them pass validation.
        genome_version = analysis_dict.get("genome_version", "hg19")
        with (
            atomic_output_path(segment_file) as segment_tmp,
            atomic_output_path(segment_file_extended) as extended_tmp,
            atomic_output_path(segment_file_map) as map_tmp,
        ):
            write_segments(sample, chr_dict, obs_dict, genome_version, segment_tmp, extended_tmp, map_tmp)
            if not segment_files_valid(segment_tmp, extended_tmp, map_tmp):
                raise RuntimeError(f"Segmentation outputs failed validation for {sample.name}")
```

### Checking instead of catching: `modules/utils.py`

No `try`/`except`: a named regular expression decides whether the text is a
number, and `math.isfinite` guards `int()`. Each check returns early, one
per line.

```python
# Text that float() accepts: decimal or scientific notation, inf, nan
FLOAT_PATTERN = re.compile(
    r"[+-]?((\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?|inf|infinity|nan)",
    re.IGNORECASE,
)


def safe_float(value):
    """Return a float or None for missing / malformed numeric fields."""
    if value is None:
        return None

    value = str(value).strip()
    if value == "" or value == ".":
        return None

    if not FLOAT_PATTERN.fullmatch(value):
        return None
    return float(value)


def safe_int(value):
    """Return an int or None for missing / malformed numeric fields."""
    numeric_value = safe_float(value)
    if numeric_value is None:
        return None

    # nan and inf have no integer value
    if not math.isfinite(numeric_value):
        return None
    return int(numeric_value)
```

### Reading a file that may be missing or wrong: `modules/utils.py`

Start from the default, check the file exists, check the type with
`isinstance`, warn with an f-string, and return early.

```python
def read_stage_manifest(manifest_path):
    """
    The stage manifest as a dict with "version" and "stages". A missing file,
    or one that does not hold a JSON object, gives an empty manifest. The
    manifest is always written atomically, so it is never half-written.
    """
    manifest = {"version": 1, "stages": {}}
    if not Path(manifest_path).is_file():
        return manifest

    with open(manifest_path, "r", encoding="utf-8") as handle:
        loaded_manifest = json.load(handle)
    if not isinstance(loaded_manifest, dict):
        logging.warning(
            f" WARNING: Replacing invalid GRAPES2 stage manifest {manifest_path}"
        )
        return manifest

    manifest = loaded_manifest
    manifest.setdefault("version", 1)
    manifest.setdefault("stages", {})
    return manifest
```

### Several lists filled in one loop: `modules/hmmnb.py`

One empty list per value, one loop that fills them all, then the result
built in a separate, readable step.

```python
def region_arrays(obs_dict, sample, chromosome):
    """
    Values of one sample on one chromosome as NumPy arrays (one entry per
    target, in genomic order): normalized depth, background mean and
    standard deviation, and expected copies.
    """
    depth = []
    bg_mean = []
    bg_std = []
    expected_cn = []
    for region in obs_dict[chromosome]:
        values = region[sample]
        depth.append(values["normalized_depth"])
        bg_mean.append(values["bg_mean"])
        bg_std.append(values["bg_std"])
        expected_cn.append(values.get("expected_cn", 2.0))

    arrays = {
        "depth": np.asarray(depth, dtype=float),
        "bg_mean": np.asarray(bg_mean, dtype=float),
        "bg_std": np.asarray(bg_std, dtype=float),
        "expected_cn": np.asarray(expected_cn, dtype=float),
    }
    return arrays
```

### Splitting work into small functions: `modules/utils.py`

A tiny helper that does one thing (`write_chunk`), used by a function with a
plain loop. The comment says why the last `if` exists.

```python
def write_chunk(file_name, chunk_number, lines):
    """Write LINES to FILE_NAME_chunk_N.bed and return that name."""
    chunk_file_name = f"{file_name}_chunk_{chunk_number}.bed"
    with open(chunk_file_name, "w") as chunk_file:
        chunk_file.write("".join(lines))
    return chunk_file_name


def split_file(file_name, lines_per_chunk):
    """
    Split a file into chunks, each containing a certain number of lines.
    Returns a list of the chunk file names.
    """
    chunk_files = []
    chunk = []
    with open(file_name, "r") as source:
        for line in source:
            chunk.append(line)
            if len(chunk) >= lines_per_chunk:
                chunk_files.append(write_chunk(file_name, len(chunk_files), chunk))
                chunk = []
    # Leftover lines go to a last, shorter chunk
    if chunk:
        chunk_files.append(write_chunk(file_name, len(chunk_files), chunk))
    return chunk_files
```

### A docstring that explains the design: `benchmarks/cnv/cnv_benchmark.py`

The docstring says what comes out and why it is built that way (DEL and DUP
alternate, so odd counts stay balanced). Nested plain loops, no
comprehension.

```python
def sample_event_plan(counts, rng):
    """
    Shuffled list of (size class, svtype, cn) for one sample. Within each size
    class deletions and duplications alternate, starting with a random type,
    so an odd count differs by one between types.
    """
    plan = []
    for size in SIZE_CLASSES:
        first_type = rng.randrange(len(TYPES))
        for k in range(counts[size]):
            svtype, cn = TYPES[(first_type + k) % len(TYPES)]
            plan.append((size, svtype, cn))
    rng.shuffle(plan)
    return plan
```

## C++ (grapes_sv2, `bin/grapes_sv/src`)

The same rule, applied to C++: vertical and verbose. The author reads C++ at a
beginner to intermediate level, so compressed code is hard to maintain.

- One statement, declaration or loop per line. No one-liners.
- No ternary operators and no lambdas.
- Descriptive names and named constants.
- Short, documented functions.
- Use `BamRecord` (`src/BamRecord.cpp`) for BAM records.
- `src/` is the current caller; `old/` is the legacy GRAPES and is not edited.

## Outputs

- **VCF:** use the VCF specification and the field, FILTER and INFO names of
  the common callers (Manta, Delly, Lumpy/Smoove, Sniffles, GATK/GATK-SV,
  Mutect2) whenever one exists. Don't invent new names. The goal is a tool
  that feels familiar to anyone who has used those callers.
- **Breakends:** Delly style. One VCF line per junction, ALT in breakend
  notation, partner position in INFO `CHR2`/`POS2`, no `MATEID` and no `a`/`b`
  ID suffix.
- **Diagnostics** that no standard tool reports go in the TSV tables, not the
  VCF.
- **Sample column:** the VCF sample column holds the sample name from the BAM,
  not a generic `SAMPLE`.

## Words

- Say **breakpoint**, not "cut".

## Folders

- Keep folder structures simple and the same across tools: CNV and SV
  benchmarks are laid out the same way.
- Benchmark data lives in `raw` (original BAMs and their calls) and
  `simulated` (BAMulator BAMs and their calls).
- Don't leave legacy or duplicate folders behind; remove what is no longer
  needed.

## Changing code

- For open questions ("can X be improved?"), first propose a short list of
  options with the expected gain and a recommendation, then implement only
  what is chosen. A clear go-ahead ("yes please", "go with 1 and 3") means act
  without further questions.
- A refactor must not change results. Run the old and new code on the same
  BAMs and check that the VCFs, sample JSONs and call tables are identical,
  then run the tests (`python3 -m pytest -q test`).
- Benchmarks run from a frozen copy of the code, so edits to the working tree
  don't change a run halfway.
- Commit only when asked.
