"""Censored Gaussian regression on RDKit descriptors."""

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
from scipy.optimize import minimize
from scipy.special import log_ndtr

NAMES = ["intercept", "molecular_weight", "log_p", "tpsa"]


def dataset(data):
    rows = []
    seen = set()
    for s in data["smiles"]:
        mol = Chem.MolFromSmiles(s)
        if not mol or not mol.GetNumAtoms():
            raise ValueError("invalid molecule")
        key = Chem.MolToSmiles(mol)
        if key in seen:
            raise ValueError("duplicate compound")
        seen.add(key)
        rows.append(
            [Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol)]
        )
    bounds = []
    for a, b in data["bounds"]:
        if (a is None and b is None) or any(
            t is not None and not np.isfinite(t) for t in (a, b)
        ):
            raise ValueError("invalid bounds")
        bounds.append([-np.inf if a is None else a, np.inf if b is None else b])
    if len(rows) != len(bounds) or not rows:
        raise ValueError("unmatched data")
    lo, hi = np.asarray(bounds, float).T
    if np.any(lo > hi):
        raise ValueError("reversed limits")
    return np.array(rows), lo, hi


def log_probability(mu, sd, lo, hi):
    """Log density at exact points and log mass otherwise."""
    lower = (lo - mu) / sd
    upper = (hi - mu) / sd
    exact = lo == hi
    out = np.empty_like(lower)
    out[exact] = -0.5 * lower[exact] ** 2 - np.log(sd) - 0.5 * np.log(2 * np.pi)
    a, b = lower[~exact], upper[~exact]
    left = np.where(a > 0, -b, a)
    right = np.where(a > 0, -a, b)
    base = log_ndtr(right)
    with np.errstate(divide="ignore"):
        out[~exact] = base + np.log(-np.expm1(log_ndtr(left) - base))
    return out


def fit(x, lo, hi, penalty):
    exact = lo[lo == hi]
    if np.unique(exact).size < 2:
        raise ValueError("need two distinct exact values")
    if penalty <= 0 or not np.isfinite(penalty):
        raise ValueError("invalid penalty")
    center = x.mean(0)
    scale = x.std(0)
    scale[scale < 1e-10] = 1
    z = (x - center) / scale

    def objective(w):
        lp = log_probability(w[0] + z @ w[1:-1], np.exp(w[-1]), lo, hi)
        return -lp.sum() + 0.5 * penalty * np.sum(w[1:-1] ** 2)

    initial = np.r_[exact.mean(), np.zeros(x.shape[1]), np.log(exact.std())]
    opt = minimize(
        objective,
        initial,
        method="L-BFGS-B",
        bounds=[(None, None)] * (len(initial) - 1) + [(-6, 6)],
    )
    if not opt.success:
        raise ValueError("likelihood optimization failed")
    coef = opt.x[1:-1] / scale
    return np.r_[opt.x[0] - center @ coef, coef], float(np.exp(opt.x[-1]))


def analyze(data):
    x, lo, hi = dataset(data)
    w, sd = fit(x, lo, hi, data.get("penalty", 1))
    pred = w[0] + x @ w[1:]
    return {
        "coefficients": dict(zip(NAMES, w.tolist())),
        "sigma": sd,
        "fitted": pred.tolist(),
        "log_likelihood": float(log_probability(pred, sd, lo, hi).sum()),
        "scale_at_bound": bool(abs(np.log(sd)) > 5.999),
    }
