"""Tests that the YAML files of the repository parse, and that each workflow is one mapping."""

import unittest
from pathlib import Path

import yaml

from check_loosened_tests import git


class TestYaml(unittest.TestCase):
    def test_parses(self) -> None:
        root = Path(git("rev-parse", "--show-toplevel").decode().strip())
        for path in git("ls-files", "-z", "*.yml", "*.yaml").decode().split("\0")[:-1]:
            with self.subTest(path=path):
                try:
                    docs = list(yaml.safe_load_all((root / path).read_bytes()))
                except yaml.YAMLError as e:
                    self.fail(f"{path}: {e}")
                if path.startswith(".github/workflows/"):
                    self.assertEqual([type(doc) for doc in docs], [dict])


if __name__ == "__main__":
    unittest.main()
