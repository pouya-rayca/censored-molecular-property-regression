"""Read a JSON experiment specification and write a reproducible report."""

import argparse
import json
from pathlib import Path

from .audit import audit
from .model import analyze


def main():
    parser = argparse.ArgumentParser(
        description="Fit molecular descriptor models to exact, bounded and censored measurements by maximum likelihood."
    )
    parser.add_argument("input", type=Path, help="experiment JSON")
    args = parser.parse_args()
    try:
        data = json.loads(args.input.read_text(encoding="utf-8"))
        result = analyze(data)
        result["audit"] = audit(data, result)
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    except (ValueError, TypeError, KeyError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
