"""Read the documented fields only from the frozen source files."""

from pathlib import Path
import tempfile
import unittest

from . import data


class DataTest(unittest.TestCase):
    def test_hash_before_parse(self):
        with tempfile.TemporaryDirectory() as root:
            (Path(root) / "meg.Rda").write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "sha256"):
                data.read(Path(root), "meg")

    def test_unknown_study(self):
        with self.assertRaises(KeyError):
            data.read(Path("."), "other")

    def test_names_and_factors(self):
        self.assertEqual(data.number("2"), 2)
        self.assertEqual(data.number(1.0), 1)
        with self.assertRaises(ValueError):
            data.number(1.05)
