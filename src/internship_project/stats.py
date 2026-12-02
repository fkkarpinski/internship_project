"""Statistical helpers shared by the notebooks.

Nothing here depends on the DMS data; the functions take arrays so they can be
unit-tested and reused for the reliability, per-position testing and
specification-grid sections.
"""

from __future__ import annotations

import numpy as np
from scipy import stats as sps

__all__ = [
    "benjamini_hochberg",
    "freedman_lane_permutation",
    "reliability_from_reported_se",
    "detectable_partial_r",
    "fisher_z",
    "jackknife_interval",
    "partial_correlation",
    "spearman_brown",
    "split_half_reliability",
]


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    """Return Benjamini-Hochberg q-values (step-up FDR) for ``p_values``."""
    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1:
        raise ValueError("p_values must be one-dimensional.")
    if np.isnan(p).any():
        raise ValueError("p_values must not contain NaN.")
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    # Enforce monotonicity from the largest p-value downwards.
    monotone = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n, dtype=float)
    q[order] = monotone
    return np.minimum(q, 1.0)


def spearman_brown(half_correlation: float | np.ndarray) -> float | np.ndarray:
    """Correct a split-half correlation to full test length: ``2r / (1 + r)``."""
    r = np.asarray(half_correlation, dtype=float)
    return 2 * r / (1 + r)


def split_half_reliability(
    values: np.ndarray,
    group_codes: np.ndarray,
    n_repeats: int = 200,
    seed: int = 20251201,
) -> np.ndarray:
    """Split-half reliability of group means, repeated ``n_repeats`` times.

    ``values`` is ``(n_observations, n_variables)``; ``group_codes`` assigns each
    observation to a group (here: a receptor position). Each repeat splits the
    observations inside every group into two equal halves, averages each half,
    correlates the two vectors of group means across groups, and applies the
    Spearman-Brown correction.

    Returns an ``(n_repeats, n_variables)`` array of corrected reliabilities, so
    the caller can report a median and a percentile interval.

    Groups with an odd number of observations drop one observation per repeat,
    chosen at random, so the two halves always have equal weight. Because the
    halves hold about half the substitutions of a position, the correction is to
    the length of two halves rather than to the full odd count; with 18 or 19
    substitutions per position the difference is negligible.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 2:
        raise ValueError("values must be a 2-D (observations x variables) array.")
    group_codes = np.asarray(group_codes)
    if group_codes.shape[0] != values.shape[0]:
        raise ValueError("group_codes must have one entry per observation.")
    if not np.isfinite(values).all():
        raise ValueError("values must be finite.")

    order = np.argsort(group_codes, kind="stable")
    sorted_values = values[order]
    sorted_codes = group_codes[order]
    boundaries = np.searchsorted(sorted_codes, np.unique(sorted_codes))
    groups = [g for g in np.split(np.arange(len(sorted_codes)), boundaries[1:]) if len(g) >= 2]
    if len(groups) < 3:
        raise ValueError("Need at least three groups with two observations each.")

    rng = np.random.default_rng(seed)
    n_variables = values.shape[1]
    out = np.empty((n_repeats, n_variables), dtype=float)
    for repeat in range(n_repeats):
        first = np.empty((len(groups), n_variables))
        second = np.empty((len(groups), n_variables))
        for position, group in enumerate(groups):
            shuffled = rng.permutation(group)
            half = len(group) // 2
            first[position] = sorted_values[shuffled[:half]].mean(axis=0)
            second[position] = sorted_values[shuffled[half : 2 * half]].mean(axis=0)
        for variable in range(n_variables):
            r = np.corrcoef(first[:, variable], second[:, variable])[0, 1]
            out[repeat, variable] = spearman_brown(r)
    return out


def reliability_from_reported_se(
    effects: np.ndarray,
    standard_errors: np.ndarray,
    group_codes: np.ndarray,
) -> np.ndarray:
    """Reliability of group means implied by the *supplied* standard errors.

    This is the second, independent route to reliability, and the one that uses
    the uncertainty the dataset ships with rather than a resampling assumption.
    For each variable: the sampling variance of a group mean of ``k``
    observations is ``mean(se**2) / k``, averaged over groups; reliability is
    then ``1 - noise_variance / observed_variance`` of the group means.

    The two routes answer slightly different questions and need not agree.
    Supplied standard errors from a shrinkage or posterior model are typically
    conservative, in which case this estimate is a *lower bound* on reliability
    and hence yields an *upper bound* on any disattenuated correlation. A value
    above 1 for the ratio ``observed_r / ceiling`` is the signature of that: a
    correlation cannot exceed its own attenuation ceiling, so exceeding it means
    the standard errors overstate the reproducible noise, errors are correlated
    between variables, or both.

    Returns one reliability per column of ``effects``.
    """
    effects = np.asarray(effects, dtype=float)
    standard_errors = np.asarray(standard_errors, dtype=float)
    if effects.shape != standard_errors.shape:
        raise ValueError("effects and standard_errors must have the same shape.")
    if effects.ndim != 2:
        raise ValueError("effects must be a 2-D (observations x variables) array.")
    group_codes = np.asarray(group_codes)
    if group_codes.shape[0] != effects.shape[0]:
        raise ValueError("group_codes must have one entry per observation.")
    if not (np.isfinite(effects).all() and np.isfinite(standard_errors).all()):
        raise ValueError("effects and standard_errors must be finite.")
    if (standard_errors <= 0).any():
        raise ValueError("standard_errors must be positive.")

    groups = np.unique(group_codes)
    n_variables = effects.shape[1]
    group_means = np.empty((len(groups), n_variables))
    mean_sampling_variance = np.empty((len(groups), n_variables))
    for index, group in enumerate(groups):
        rows = group_codes == group
        size = int(rows.sum())
        group_means[index] = effects[rows].mean(axis=0)
        mean_sampling_variance[index] = (standard_errors[rows] ** 2).mean(axis=0) / size

    noise_variance = mean_sampling_variance.mean(axis=0)
    observed_variance = group_means.var(axis=0, ddof=1)
    return 1.0 - noise_variance / observed_variance


def fisher_z(r: np.ndarray | float) -> np.ndarray | float:
    """Fisher's variance-stabilising transform ``arctanh(r)``."""
    return np.arctanh(np.clip(np.asarray(r, dtype=float), -0.999999, 0.999999))


def partial_correlation(
    y: np.ndarray, x: np.ndarray, controls: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray]:
    """Partial Pearson correlation of ``y`` and ``x`` given ``controls``.

    ``controls`` is a design matrix that must already include an intercept
    column. Returns the correlation and the two residual vectors, which the
    permutation test reuses.
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    controls = np.asarray(controls, dtype=float)
    y_residuals = y - controls @ np.linalg.lstsq(controls, y, rcond=None)[0]
    x_residuals = x - controls @ np.linalg.lstsq(controls, x, rcond=None)[0]
    return float(np.corrcoef(x_residuals, y_residuals)[0, 1]), x_residuals, y_residuals


def jackknife_interval(
    estimates: np.ndarray, full_estimate: float
) -> dict[str, float]:
    """Delete-one jackknife standard error and 95% interval.

    ``estimates`` holds the statistic recomputed with one unit (here: one
    ligand, and with it every pair containing it) removed. For ``n`` units the
    jackknife standard error is ``sqrt((n - 1) / n * sum((e_i - mean(e))**2))``.
    """
    estimates = np.asarray(estimates, dtype=float)
    n = estimates.size
    if n < 3:
        raise ValueError("Need at least three delete-one estimates.")
    deviation = estimates - estimates.mean()
    se = float(np.sqrt((n - 1) / n * np.sum(deviation**2)))
    bias_corrected = float(n * full_estimate - (n - 1) * estimates.mean())
    critical = float(sps.t.ppf(0.975, n - 1))
    return {
        "n_units": n,
        "jackknife_se": se,
        "jackknife_bias_corrected": bias_corrected,
        "ci_low": full_estimate - critical * se,
        "ci_high": full_estimate + critical * se,
        "min_estimate": float(estimates.min()),
        "max_estimate": float(estimates.max()),
    }


def detectable_partial_r(
    n_units: int, n_controls: int, power: float = 0.80, alpha: float = 0.05
) -> float:
    """Smallest partial correlation detectable at the given power.

    ``n_units`` is the effective number of independent observations, which for a
    ligand-level permutation test is the number of ligands, not the number of
    pairs. Uses the normal approximation to the Fisher-z distribution with
    ``se = 1 / sqrt(n - n_controls - 3)``; the result is an order-of-magnitude
    guide, not an exact power calculation.
    """
    degrees = n_units - n_controls - 3
    if degrees <= 0:
        raise ValueError("Too few units for a Fisher-z power approximation.")
    se = 1.0 / np.sqrt(degrees)
    z_needed = (sps.norm.ppf(1 - alpha / 2) + sps.norm.ppf(power)) * se
    return float(np.tanh(z_needed))


def freedman_lane_permutation(
    response: np.ndarray,
    predictor: np.ndarray,
    controls: np.ndarray,
    pair_rows: np.ndarray,
    pair_cols: np.ndarray,
    n_units: int,
    n_permutations: int = 9999,
    seed: int = 20251201,
) -> dict[str, object]:
    """Ligand-level permutation test for a partial correlation between pairs.

    The observations are ligand *pairs*, which share ligands and are therefore
    not independent: permuting pairs would destroy the dependence structure and
    give an anticonservative p-value. Instead this follows Freedman and Lane:
    the response is residualised on the controls, those residuals are written
    into a symmetric ligand-by-ligand matrix, the matrix is relabelled by
    permuting ligands jointly in rows and columns, the permuted residuals are
    added back to the fitted values, and the partial correlation is recomputed.

    ``pair_rows`` and ``pair_cols`` give each pair's position in the ligand
    matrix; ``n_units`` is the number of ligands.

    The permutation loop is vectorised using two identities. Writing ``M`` for
    the residual-maker of the control design, ``M`` is symmetric and idempotent,
    and the residualised predictor already satisfies ``M x_res = x_res``. Hence
    the numerator ``x_res . M y`` equals ``x_res . y``, and only the norm of
    ``M y`` has to be recomputed per permutation.

    Returns the observed partial correlation, the two-sided p-value, and the
    permutation distribution.
    """
    response = np.asarray(response, dtype=float)
    predictor = np.asarray(predictor, dtype=float)
    controls = np.asarray(controls, dtype=float)
    n_pairs = response.size
    if predictor.size != n_pairs or controls.shape[0] != n_pairs:
        raise ValueError("response, predictor and controls must agree in length.")
    if pair_rows.size != n_pairs or pair_cols.size != n_pairs:
        raise ValueError("pair_rows and pair_cols must have one entry per pair.")

    observed, predictor_residuals, response_residuals = partial_correlation(
        response, predictor, controls
    )

    pseudo_inverse = np.linalg.pinv(controls)
    residual_maker = np.eye(n_pairs) - controls @ pseudo_inverse

    residual_matrix = np.zeros((n_units, n_units))
    residual_matrix[pair_rows, pair_cols] = response_residuals
    residual_matrix[pair_cols, pair_rows] = response_residuals

    rng = np.random.default_rng(seed)
    permuted = np.empty((n_permutations, n_pairs))
    for index in range(n_permutations):
        shuffle = rng.permutation(n_units)
        permuted[index] = residual_matrix[shuffle[pair_rows], shuffle[pair_cols]]

    numerators = permuted @ predictor_residuals
    projected = permuted @ residual_maker
    denominators = np.linalg.norm(predictor_residuals) * np.sqrt(
        (projected**2).sum(axis=1)
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        distribution = np.where(denominators > 0, numerators / denominators, 0.0)

    n_extreme = int(np.count_nonzero(np.abs(distribution) >= abs(observed) - 1e-12))
    return {
        "partial_r": observed,
        "p_permutation": (n_extreme + 1) / (n_permutations + 1),
        "n_permutations": n_permutations,
        "distribution": distribution,
        "predictor_residuals": predictor_residuals,
        "response_residuals": response_residuals,
    }
