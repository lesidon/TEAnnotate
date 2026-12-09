#!/usr/bin/env python3
"""Check that a smoke test produced a usable software version report."""

import argparse
import sys
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.exit("Version check requires PyYAML in the smoke-test Python environment.")

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("versions_file", type=Path)
parser.add_argument("--expect-tetrimmer", choices=("on", "off"))
args = parser.parse_args()
path = args.versions_file
try:
    versions = yaml.safe_load(path.read_text(encoding="utf-8"))
except (OSError, yaml.YAMLError) as exc:
    sys.exit(f"{path}: {exc}")

if not isinstance(versions, dict) or not versions or any(
    not isinstance(tools, dict) or not tools for tools in versions.values()
):
    sys.exit(f"{path}: expected a nonempty mapping of steps to tool versions")

if args.expect_tetrimmer:
    ran = any(str(step).split(":")[-1] == "TETRIMMER" for step in versions)
    if ran != (args.expect_tetrimmer == "on"):
        sys.exit(f"{path}: expected TEtrimmer {args.expect_tetrimmer}")

print(f"ok    {path} (parsed YAML, {len(versions)} version entries)")
