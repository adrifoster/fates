#!/usr/bin/env python
"""
Add a 7th fuel (litter) class, 'moss', to a FATES JSON parameter file.

Every parameter dimensioned by fates_litterclass gets one more value appended. By
default the moss value is copied from the 'dead leaves' class of the same file (so
calibrated values carry over); these are PLACEHOLDERS until moss-specific values are
available. Use --value NAME=VALUE to set specific moss values.

The file is edited as text so its formatting (and diff) is preserved.

Usage:
    python add_moss_fuel_class.py --fin params.json --fout params_moss.json
    python add_moss_fuel_class.py --fin params.json --fout params_moss.json \\
        --value fates_fire_SAV=20.0 --value fates_fire_FBD=10.0
"""

import argparse
import json
import re
import sys

DIM_NAME = "fates_litterclass"
OLD_NUM_CLASSES = 6
DEAD_LEAVES_INDEX = 4  # 0-based index of 'dead leaves' (FatesFuelClassesMod: 5)
MOSS_NAME = "moss"


def commandline_args():
    """Parse command-line arguments"""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--fin", required=True, help="input JSON parameter file")
    parser.add_argument("--fout", required=True, help="output JSON parameter file")
    parser.add_argument(
        "--value",
        action="append",
        default=[],
        metavar="NAME=VALUE",
        help="set moss value for a parameter (repeatable); default copies dead leaves",
    )
    return parser.parse_args()


def parse_overrides(pairs: list[str]) -> dict[str, float]:
    """Parse NAME=VALUE overrides"""
    overrides = {}
    for pair in pairs:
        name, _, value = pair.partition("=")
        if not value:
            sys.exit(f"Bad --value '{pair}', expected NAME=VALUE")
        overrides[name] = float(value)
    return overrides


def append_to_data(text: str, param_name: str, new_value) -> str:
    """Append a value to the "data": [...] array of one parameter block"""
    start = text.find(f'"{param_name}": {{')
    if start < 0:
        sys.exit(f"Could not find parameter {param_name}")
    match = re.compile(r'("data":\s*\[)(.*?)(\])', re.S).search(text, start)
    if match is None:
        sys.exit(f"Could not find data array for {param_name}")
    new_item = json.dumps(new_value)
    replacement = f"{match.group(1)}{match.group(2)}, {new_item}{match.group(3)}"
    return text[: match.start()] + replacement + text[match.end():]


def main():
    """Add moss fuel class to a parameter file"""
    args = commandline_args()
    overrides = parse_overrides(args.value)

    with open(args.fin, encoding="utf-8") as in_file:
        text = in_file.read()
    params = json.loads(text)

    num_classes = params["dimensions"][DIM_NAME]
    if num_classes != OLD_NUM_CLASSES:
        sys.exit(
            f"{args.fin} has {DIM_NAME} = {num_classes}; expected {OLD_NUM_CLASSES}. "
            "Has moss already been added?"
        )

    litter_params = [
        name
        for name, param in params["parameters"].items()
        if param.get("dims") == [DIM_NAME]
    ]
    unknown = set(overrides) - set(litter_params)
    if unknown:
        sys.exit(f"Not {DIM_NAME} parameters: {sorted(unknown)}")

    # update dimension
    text, count = re.subn(
        rf'("{DIM_NAME}":\s*){OLD_NUM_CLASSES}\b',
        rf"\g<1>{OLD_NUM_CLASSES + 1}",
        text,
        count=1,
    )
    if count != 1:
        sys.exit(f"Could not update dimension {DIM_NAME}")

    for name in litter_params:
        data = params["parameters"][name]["data"]
        if params["parameters"][name].get("dtype") == "string":
            new_value = MOSS_NAME
        elif name in overrides:
            new_value = overrides[name]
        else:
            new_value = data[DEAD_LEAVES_INDEX]
        text = append_to_data(text, name, new_value)
        print(f"{name}: moss = {new_value}")

    # check result
    new_params = json.loads(text)
    for name in litter_params:
        assert len(new_params["parameters"][name]["data"]) == OLD_NUM_CLASSES + 1, name

    with open(args.fout, "w", encoding="utf-8") as out_file:
        out_file.write(text)
    print(f"Wrote {args.fout}")


if __name__ == "__main__":
    main()
