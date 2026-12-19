"""Group measurements in contiguous batches without losing their pairing."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Assay:
    batch: tuple[str, ...]
    starts: np.ndarray
    group: np.ndarray
    x: np.ndarray
    lo: np.ndarray
    hi: np.ndarray

    @classmethod
    def from_rows(cls, rows):
        """Read batch, covariate and bounds. Numeric covariates are already scaled."""
        if not isinstance(rows, list) or not rows:
            raise ValueError("Expected a nonempty list of observations")
        names, x, limits = [], [], []
        for r in rows:
            if not isinstance(r, dict) or set(r) != {"batch", "x", "bounds"}:
                raise ValueError("Each observation requires batch, x and bounds")
            if not isinstance(r["batch"], str) or not r["batch"].strip():
                raise ValueError("Missing batch name")
            pair = r["bounds"]
            if not isinstance(pair, list) or len(pair) != 2 or pair == [None, None]:
                raise ValueError("Each observation needs at least one finite limit")
            for n in [r["x"], *(v for v in pair if v is not None)]:
                if type(n) not in (int, float) or not np.isfinite(n):
                    raise ValueError("Expected finite numerical measurements")
            a, b = pair
            if a is not None and b is not None and a > b:
                raise ValueError("Reversed limits")
            names.append(r["batch"])
            x.append(r["x"])
            limits.append([-np.inf if a is None else a, np.inf if b is None else b])
        keys, group = np.unique(names, return_inverse=True)
        order = np.argsort(group, kind="stable")
        group = group[order]
        starts = np.r_[0, np.flatnonzero(np.diff(group)) + 1]
        design = np.column_stack(
            (np.ones(len(rows)), np.asarray(x, dtype=float)[order])
        )
        lo, hi = np.asarray(limits, dtype=float)[order].T
        return cls(tuple(keys.tolist()), starts, group, design, lo, hi)

    def totals(self, values):
        return np.add.reduceat(values, self.starts, axis=0)

    @property
    def sizes(self):
        return np.diff(np.r_[self.starts, len(self.group)])

    def diagnostics(self):
        x = self.x[:, 1]
        means = self.totals(x) / self.sizes
        within = x - means[self.group]
        total = float(np.sum((x - x.mean()) ** 2))
        return {
            "rows": len(x),
            "batches": len(self.batch),
            "paired_batches": int(np.sum(self.sizes > 1)),
            "exact": int(np.sum(self.lo == self.hi)),
            "left": int(np.isneginf(self.lo).sum()),
            "right": int(np.isposinf(self.hi).sum()),
            "interval": int(
                np.sum(
                    np.isfinite(self.lo) & np.isfinite(self.hi) & (self.lo < self.hi)
                )
            ),
            "within_x_fraction": float(within @ within / total) if total > 0 else None,
        }
