import glob
import importlib
import os
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class ImportTests(unittest.TestCase):
    def test_entry_point_and_all_modules_import(self):
        """
        Verify entry point and all modules import.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        importlib.import_module("grapes2")
        for path in sorted(glob.glob(os.path.join(ROOT, "modules", "*.py"))):
            name = "modules." + os.path.splitext(os.path.basename(path))[0]
            with self.subTest(module=name):
                importlib.import_module(name)


if __name__ == "__main__":
    unittest.main()
