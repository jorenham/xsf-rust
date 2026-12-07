"""Tests that the YAML files of the repository parse."""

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
                    yaml.safe_load((root / path).read_text())
                except yaml.YAMLError as e:
                    self.fail(f"{path}: {e}")


if __name__ == "__main__":
    unittest.main()
