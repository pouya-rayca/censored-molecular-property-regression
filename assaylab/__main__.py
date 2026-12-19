"""Censored Gaussian regression with random batch effects."""

import argparse
import json
from pathlib import Path

from .data import Assay
from .estimate import compare
from .study import study


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    model = commands.add_parser(
        "fit", help="fit grouped and independent models to a JSON row array"
    )
    model.add_argument("input", type=Path)
    model.add_argument("--nodes", type=int, default=48)
    experiment = commands.add_parser(
        "study", help="measure dependence of interval coverage on batch allocation"
    )
    experiment.add_argument("--seed", type=int, default=473)
    experiment.add_argument("--repeats", type=int, default=80)
    args = parser.parse_args()
    try:
        if args.command == "fit":
            data = Assay.from_rows(json.loads(args.input.read_text()))
            report = compare(data, args.nodes)
        else:
            report = study(args.seed, args.repeats)
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, TypeError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
