"""Focal interval chaining of contigs (--remapper chain)."""

import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD_DIR = ROOT / "bin/grapes_sv/.build/grapes_sv2"
SOURCE_DIR = ROOT / "bin/grapes_sv/src"


class ChainTests(unittest.TestCase):
    """Split simulated contigs into the reference pieces they are made of."""

    def test_chain_pieces_of_simulated_contigs(self):
        """
        An inversion gives three pieces; a mismatch and a small deletion keep one
        piece; inserted bases are a gap; a contig from elsewhere has no chain.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        objects = []
        for name in ("Chain", "Sequence"):
            path = BUILD_DIR / f"{name}.o"
            if not path.is_file():
                self.skipTest("Build grapes_sv2 before running chain tests")
            objects.append(str(path))

        with tempfile.TemporaryDirectory(prefix="grapes_chain_test_") as temporary:
            executable = Path(temporary) / "chain_pieces"
            source = ROOT / "test/chain_pieces.cpp"
            command = ["g++", "-std=c++17", f"-I{SOURCE_DIR}", str(source)]
            command.extend(objects)
            command.extend(["-o", str(executable)])
            subprocess.run(command, check=True, capture_output=True, text=True)

            result = subprocess.run([str(executable)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
