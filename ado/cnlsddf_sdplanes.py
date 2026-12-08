"""Training-SD minimum-norm VRS supporting planes at fixed fitted distances."""
import sys
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse


def predict(train, test, distances, direction, *, return_slopes=False):
    """Return the envelope and optionally its row-specific slopes in input units."""
    # Subtract an observed value before averaging: identical non-binary decimals
    # can have a spurious nonzero SD when their uncentered sum is rounded.
    offsets = train - train[0]
    scale = offsets.std(axis=0, ddof=1)
    invalid = np.flatnonzero(~np.isfinite(scale) | (scale <= 0))
    if invalid.size:
        positions = ", ".join(str(j + 1) for j in invalid)
        raise ValueError(f"training SD must be finite and positive for coordinate(s) {positions} "
                         "(inputs followed by outputs)")
    center = offsets.mean(axis=0)
    z = (offsets - center) / scale
    points = ((test - train[0]) - center) / scale
    g = direction / scale
    # Work in a fixed direction length so support tolerances scale with distance.
    length = np.linalg.norm(g)
    if not np.isfinite(length) or length <= 0:
        raise ValueError("standardized direction must have finite positive length")
    g = g / length
    d = distances * length
    k = len(g)
    P = sparse.eye(k, format="csc")
    q = np.zeros(k)
    envelope = np.full(len(points), np.inf)
    if return_slopes:
        slopes = np.empty_like(train, dtype=float)
    for i, anchor in enumerate(z):
        other = np.arange(len(z)) != i
        delta = z[other] - anchor
        rhs = d[other] - d[i] - 1e-11
        C = sparse.csc_matrix(np.vstack((g, -delta, -np.eye(k))))
        h = np.r_[1., -rhs, np.zeros(k)]
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1e-11
        for reg in (settings.static_regularization_constant, 1e-10, 1e-12):
            settings.static_regularization_constant = reg
            sol = clarabel.DefaultSolver(P, q, C, h, [clarabel.ZeroConeT(1),
                clarabel.NonnegativeConeT(len(h)-1)], settings).solve()
            if str(sol.status) not in ("Solved", "AlmostSolved"):
                continue
            b = np.asarray(sol.x)
            dual = np.asarray(sol.z).copy()
            dual[1:] = np.maximum(0, dual[1:])
            normal = C.T @ dual
            norm_squared = b @ b
            gap = abs(.5 * (norm_squared + normal @ normal) + h @ dual)
            if (np.max(rhs - delta @ b) < 2e-9 and abs(b @ g - 1) < 1e-9 and b.min() > -1e-9
                    and gap < 1e-7 * max(1., norm_squared)):
                break
        else:
            raise ValueError(f"no verified supporting plane at training row {i+1}")
        if return_slopes:
            slopes[i] = (b / length) / scale
        envelope = np.minimum(envelope, d[i] + (points - anchor) @ b)
    result = envelope / length
    if not np.isfinite(result).all():
        raise ValueError("nonfinite SD-weighted prediction")
    return (result, slopes) if return_slopes else result


if __name__ == "__main__":
    train_file, test_file, direction_file, out = map(Path, sys.argv[1:])
    data = np.loadtxt(train_file, ndmin=2)
    try:
        scores = predict(data[:, :-1], np.loadtxt(test_file, ndmin=2), data[:, -1],
                         np.loadtxt(direction_file, ndmin=1))
    except ValueError as exc:
        sys.exit(f"sdminnorm: {exc}")
    np.savetxt(out, scores, fmt="%.17g")
