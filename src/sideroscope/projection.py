"""Fast, auditable diversity summaries from two supplied, non-negative role tables.

Only finite, measured values enter the sums. Remove unknown species from both
tables before calling and record their abundance via unknown_mass. No imputation.
"""
from __future__ import annotations

import numpy as np


def _measure(a: np.ndarray, unseen: float):
    total = a.sum(axis=0)
    peak = a.max(axis=0, initial=0.0)
    sq = np.einsum("ij,ij->j", a, a)
    valid = total > 0
    h = np.full_like(total, np.nan)
    h[valid] = np.maximum(0., 1. - sq[valid] / total[valid] ** 2)
    lower, upper = h.copy(), h.copy()
    if np.any(unseen > 0):
        unseen = np.broadcast_to(unseen, total.shape)
        den = (total + unseen) ** 2
        lower[valid] = np.maximum(0., 1. - (sq + 2. * peak * unseen + unseen ** 2)[valid] / den[valid])
        upper[valid] = 1. - sq[valid] / den[valid]
    shares = np.divide(a, total, out=np.zeros_like(a), where=valid)
    return total, peak, h, lower, upper, shares


def summarize(abundance, synthesis, uptake, *, min_score=0.08, min_contribution=1e-5, unknown_mass=0.0):
    """Rows are species, columns are systems. Abundance is a fraction of the full profile."""
    a = np.asarray(abundance, dtype=float)
    s, u = np.asarray(synthesis, dtype=float), np.asarray(uptake, dtype=float)
    if a.ndim != 1 or s.ndim != 2 or s.shape != u.shape or s.shape[0] != len(a) or not s.shape[1]:
        raise ValueError("Need one abundance per species and matching species-by-system matrices")
    if not all(np.isfinite(m).all() and (m >= 0.).all() and (m <= 1.).all() for m in (a, s, u)):
        raise ValueError("Input abundance and reference scores must be finite fractions in [0,1]")
    if not (0 <= min_score <= 1 and 0 < min_contribution <= 1 and 0 <= unknown_mass <= 1):
        raise ValueError("Invalid thresholds or unassigned mass")
    if a.sum() + unknown_mass > 1.000001:
        raise ValueError("Assigned plus unassigned fractions exceed 1")
    return _kernel(a[:, None], s, u, min_score, min_contribution, unknown_mass)


def _kernel(a, s, u, min_score, min_contribution, unknown_mass):
    x = a * np.where(s >= min_score, s, 0.)
    y = a * np.where(u >= min_score, u, 0.)
    ms, ts, hs, ls, us, ps = _measure(x, unknown_mass)
    mu, tu, hu, lu, uu, pu = _measure(y, unknown_mass)
    vs, vu = ts >= min_contribution, tu >= min_contribution
    valid = vs & vu

    def observed(v):
        return np.where(valid, v, np.nan)

    return dict(eligible=valid, s_observed=vs, u_observed=vu, s_mass=ms, u_mass=mu,
                s_species=(x >= min_contribution).sum(axis=0), u_species=(y >= min_contribution).sum(axis=0),
                s_top=np.where(vs, ps.max(axis=0, initial=0.), np.nan),
                u_top=np.where(vu, pu.max(axis=0, initial=0.), np.nan),
                Hs=observed(hs), Hu=observed(hu), D=observed(hu - hs),
                L=observed(np.log1p(-hs) - np.log1p(-hu)),
                overlap=observed(np.minimum(ps, pu).sum(axis=0)),
                lower=observed(lu - us), upper=observed(uu - ls))


def summarize_batch(matrices, *, unknown=None, min_score=0.08, min_contribution=1e-5):
    """Vectorize over samples with different measured taxa and a fixed system order.

    Inputs are (abundance, synthesis, uptake) triples. Arrays returned have a
    sample and a system axis. Ragged tails have exactly zero contribution.
    Callers should chunk large studies to limit the padded arrays in memory.
    """
    items = [(np.asarray(a, float), np.asarray(s, float), np.asarray(u, float)) for a, s, u in matrices]
    if not items or items[0][1].ndim != 2 or not items[0][1].shape[1]:
        raise ValueError("Expected samples with two species-by-system matrices")
    n, k = len(items), items[0][1].shape[1]
    unknown = np.zeros(n) if unknown is None else np.asarray(unknown, float)
    if (unknown.shape != (n,) or not np.isfinite(unknown).all()
            or (unknown < 0).any() or (unknown > 1).any()
            or not 0 <= min_score <= 1 or not 0 < min_contribution <= 1):
        raise ValueError("Invalid thresholds or unmatched fractions")
    if any(a.ndim != 1 or s.shape != (a.size, k) or u.shape != s.shape for a, s, u in items):
        raise ValueError("Inconsistent dimensions")
    width = max(a.size for a, _, _ in items)
    a = np.zeros((width, n))
    s, u = np.zeros((2, width, n, k))
    for i, (x, y, z) in enumerate(items):
        a[:x.size, i], s[:x.size, i], u[:x.size, i] = x, y, z
    if not all(np.isfinite(v).all() and (v >= 0).all() and (v <= 1).all() for v in (a, s, u)):
        raise ValueError("All fractions must be finite and in [0,1]")
    if (a.sum(axis=0) + unknown > 1.000001).any():
        raise ValueError("Assigned plus unassigned fractions exceed 1")
    result = _kernel(np.repeat(a, k, axis=1), s.reshape(width, n*k), u.reshape(width, n*k),
                     min_score, min_contribution, np.repeat(unknown, k))
    return {key: val.reshape(n, k) for key, val in result.items()}


def paired_delta(first, second):
    """Equal-weight differences on the *same* jointly measurable systems."""
    keep = first["eligible"] & second["eligible"]
    if not keep.any():
        return dict(n_common=0, D=np.nan, Hs=np.nan, Hu=np.nan, L=np.nan, overlap=np.nan,
                    lower=np.nan, upper=np.nan)
    avg = lambda x: float(x[keep].mean())
    ans = {key: avg(first[key] - second[key]) for key in ("D", "Hs", "Hu", "L", "overlap")}
    return dict(n_common=int(keep.sum()), **ans, lower=avg(first["lower"] - second["upper"]),
                upper=avg(first["upper"] - second["lower"]))
