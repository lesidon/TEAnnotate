#!/usr/bin/env python3
"""Check that a smoke test produced a usable software version report."""

import argparse
import csv
import sys
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.exit("Version check requires PyYAML in the smoke-test Python environment.")


class UniqueKeysLoader(yaml.SafeLoader):
    """PyYAML otherwise silently keeps the last value of a repeated step."""

    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep=deep)
        if len(mapping) != len(node.value):
            raise yaml.YAMLError(f'duplicate key in mapping at {node.start_mark}')
        return mapping


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("versions_file", type=Path)
parser.add_argument("--expect-tetrimmer", choices=("on", "off"))
parser.add_argument("--expect-starfish", help="expected version or comma-separated versions")
parser.add_argument("--stub-samplesheet", type=Path)
args = parser.parse_args()
path = args.versions_file
try:
    versions = yaml.load(path.read_text(encoding="utf-8"), Loader=UniqueKeysLoader)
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

if args.stub_samplesheet:
    with args.stub_samplesheet.open(newline="") as stream:
        fungi = sorted(row["sample"] for row in csv.DictReader(stream)
                       if row.get("organism_type") == "fungus")
    summary = path.with_name("starfish_summary.tsv")
    with summary.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        rows = list(reader)
    if reader.fieldnames != ["sample", "status", "captain_count", "reason"]:
        sys.exit(f"{summary}: unexpected columns")
    if rows != [dict(sample=s, status="stub", captain_count="NA", reason="") for s in fungi]:
        sys.exit(f"{summary}: expected one stub row per fungal sample, got {rows}")
    if fungi:
        args.expect_starfish = "stub"

if args.expect_starfish:
    values = [tools.get("starfish") for step, tools in versions.items()
              if str(step).split(":")[-1] == "STARFISH_ANNOTATE"]
    expected = args.expect_starfish.split(",")
    if values != [expected[0] if len(expected) == 1 else expected]:
        sys.exit(f"{path}: expected Starfish {expected}, got {values}")

print(f"ok    {path} (parsed YAML, {len(versions)} version entries)")
