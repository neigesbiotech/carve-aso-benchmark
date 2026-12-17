"""Compare reproduced JSON tables while allowing floating-point roundoff."""

import argparse
import json
import math
from pathlib import Path


def compare(expected, actual, path="$"):
    if type(expected) is not type(actual):
        raise ValueError(f"{path}: types differ: {type(expected).__name__} != {type(actual).__name__}")
    if isinstance(expected, dict):
        if expected.keys() != actual.keys():
            raise ValueError(f"{path}: keys differ: {expected.keys() ^ actual.keys()}")
        for key in expected:
            compare(expected[key], actual[key], f"{path}[{key!r}]")
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            raise ValueError(f"{path}: lengths differ: {len(expected)} != {len(actual)}")
        for index, (left, right) in enumerate(zip(expected, actual)):
            compare(left, right, f"{path}[{index}]")
    elif isinstance(expected, float):
        if not (math.isnan(expected) and math.isnan(actual)) and not math.isclose(
            expected, actual, rel_tol=1e-12, abs_tol=0.0
        ):
            raise ValueError(f"{path}: values differ: {expected!r} != {actual!r}")
    elif expected != actual:
        raise ValueError(f"{path}: values differ: {expected!r} != {actual!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expected", type=Path)
    parser.add_argument("actual", type=Path)
    args = parser.parse_args()
    with args.expected.open(encoding="utf-8") as file:
        expected = json.load(file)
    with args.actual.open(encoding="utf-8") as file:
        actual = json.load(file)
    try:
        compare(expected, actual)
    except ValueError as exc:
        parser.exit(1, f"Table reproduction mismatch: {exc}\n")
    print("JSON tables match within floating-point tolerance.")


if __name__ == "__main__":
    main()
