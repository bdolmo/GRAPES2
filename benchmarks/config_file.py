"""
JSON config files for the benchmark scripts, shared by the CNV and SV benchmarks.

A config holds option values under the option names of the script, e.g.

    {"bed": "panel.bed", "fasta": "/ref/hg19.fa", "events_per_sample": 24}

Values on the command line override the config. Relative paths of the options
listed in PATH_OPTIONS are relative to the config file, so a config can sit
next to its own sample lists. Keys that are not options are returned to the
script (e.g. "methods" of the CNV benchmark).
"""

import json
from pathlib import Path


def read_config(path, path_options):
    """
    The options of a config file, with relative paths made absolute.

    :param path: Path to the file read or written by this operation.
    :type path: str or pathlib.Path
    :param path_options: Option names whose relative paths resolve against the configuration
        file.
    :type path_options: sequence[str]

    :returns: The options of a config file, with relative paths made absolute.
    :rtype: dict
    """
    config = json.loads(Path(path).read_text())
    folder = Path(path).resolve().parent
    for key in path_options:
        value = config.get(key)
        if isinstance(value, str) and value and not Path(value).is_absolute():
            config[key] = str(folder / value)
    return config


def parse_with_config(parser, path_options, extra_keys=()):
    """
    Parse the command line of PARSER, taking defaults from --config FILE.
    Returns (args, extras): extras holds the config keys named in EXTRA_KEYS.
    Unknown keys are an error, so a typo in a config is not silently ignored.

    :param parser: Command-line parser whose defaults are updated from the configuration
        file.
    :type parser: argparse.ArgumentParser
    :param path_options: Option names whose relative paths resolve against the configuration
        file.
    :type path_options: sequence[str]
    :param extra_keys: Configuration keys returned separately instead of passed to the
        argument parser. Defaults to ``()``.
    :type extra_keys: sequence[str]

    :returns: Parse the command line of PARSER, taking defaults from --config FILE. Returns
        (args, extras): extras holds the config keys named in EXTRA_KEYS. Unknown keys are
        an error, so a typo in a config is not silently ignored.
    :rtype: tuple[argparse.Namespace, dict]
    """
    first, _ = parser.parse_known_args()
    extras = {}
    if getattr(first, "config", None):
        config = read_config(first.config, path_options)
        extras = {}
        for key in extra_keys:
            if key in config:
                extras[key] = config.pop(key)
        known = set()
        for action in parser._actions:
            known.add(action.dest)
        unknown = sorted(set(config) - known)
        if unknown:
            parser.error(f"{first.config}: unknown options {unknown}")
        parser.set_defaults(**config)
    return parser.parse_args(), extras
