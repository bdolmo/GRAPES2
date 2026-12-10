"""Exact local scores and admissible jump-alignment pruning."""

import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class JumpAlignmentTests(unittest.TestCase):
    """Compare integer scoring and bounds with full alignment on identical inputs."""

    def test_score_bounds_preserve_the_unrestricted_optimum(self):
        """Exercise ties, clipping, gaps, ambiguous bases and up to four windows.

        :returns: None.
        :rtype: None
        """
        directory = ROOT / "bin/grapes_sv/.build/grapes_sv2"
        objects = []
        for name in ("Align", "JumpAlign"):
            path = directory / f"{name}.o"
            if not path.is_file():
                self.skipTest("Build grapes_sv2 before running jump alignment tests")
            objects.append(str(path))
        with tempfile.TemporaryDirectory(prefix="grapes_jump_test_") as temporary:
            executable = Path(temporary) / "remap_scores"
            command = ["g++", "-std=c++17", f"-I{ROOT / 'bin/grapes_sv/src'}",
                       str(ROOT / "test/remap_scores.cpp")]
            command.extend(objects)
            command.extend(["-o", str(executable)])
            subprocess.run(command, check=True, capture_output=True, text=True)
            subprocess.run([str(executable)], check=True, capture_output=True, text=True)
