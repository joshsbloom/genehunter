"""Haploid progeny HMM for haplotype reconstruction.

Fits a 2-state Hidden Markov Model to genotype data from haploid progeny
of a diploid parent (e.g. yeast spores, plant gametes).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np


@dataclass
class HaploidHmmResult:
    """Result of haploid progeny HMM fitting."""

    posterior_a: np.ndarray  # (N, M) P(haplotype A)
    viterbi: np.ndarray  # (N, M) int, 1=hap A, 2=hap B
    crossover_prob: np.ndarray  # (N, M-1)
    log_lik: np.ndarray  # (N,)
    theta: np.ndarray  # (M-1,)
    hap_a: np.ndarray
    hap_b: np.ndarray
    crossover_map: dict  # interval-level summary
    n_progeny: int
    n_markers: int
    positions: Optional[np.ndarray]
    marker_names: list[str]
    error_rate: float
    converged: bool
    n_iter: int
    ll_trace: list[float]

    def __repr__(self) -> str:
        lines = [
            "HaploidHmmResult",
            f"  Progeny: {self.n_progeny}",
            f"  Markers: {self.n_markers}",
            f"  Error rate: {self.error_rate:.4f}",
            f"  Total log-likelihood: {self.log_lik.sum():.2f}",
        ]
        if self.n_iter > 0:
            status = "converged" if self.converged else "NOT converged"
            lines.append(f"  EM iterations: {self.n_iter} ({status})")
        lines.append(
            f"  Mean theta: {self.theta.mean():.4f} "
            f"(range {self.theta.min():.4f} - {self.theta.max():.4f})"
        )
        total_xo = sum(self.crossover_map["expected_crossovers"])
        lines.append(
            f"  Total expected crossovers: {total_xo:.1f} "
            f"({total_xo / self.n_progeny:.2f} per progeny)"
        )
        n_het = int(np.sum(self.hap_a != self.hap_b))
        lines.append(f"  Informative markers: {n_het} / {self.n_markers}")
        return "\n".join(lines)


def _haploid_fb(hap_a, hap_b, progeny, theta, error_rate):
    """Vectorized 2-state forward-backward + Viterbi for all progeny.

    Parameters
    ----------
    hap_a, hap_b : (M,) int arrays — parental haplotypes (1-indexed alleles)
    progeny : (N, M) int array — observed alleles (0=missing, 1-indexed)
    theta : (M-1,) float array — recombination fractions
    error_rate : float

    Returns
    -------
    dict with posterior_a (N,M), viterbi (N,M), crossover_prob (N,M-1), log_lik (N,)
    """
    N, M = progeny.shape
    keep = 1.0 - theta  # (M-1,)

    # Emission probabilities: (N, M) for state A and B
    emit_a = np.ones((N, M))
    emit_b = np.ones((N, M))

    for m in range(M):
        if hap_a[m] == hap_b[m]:
            continue  # uninformative — leave at 1.0
        obs = progeny[:, m]
        missing = obs == 0
        match_a = obs == hap_a[m]
        match_b = obs == hap_b[m]
        match_neither = ~missing & ~match_a & ~match_b

        emit_a[match_a, m] = 1.0 - error_rate
        emit_b[match_a, m] = error_rate
        emit_a[match_b, m] = error_rate
        emit_b[match_b, m] = 1.0 - error_rate
        emit_a[match_neither, m] = error_rate
        emit_b[match_neither, m] = error_rate
        # missing stays at 1.0

    # Forward pass (scaled)
    fwd_a = np.empty((N, M))
    fwd_b = np.empty((N, M))
    scale = np.empty((N, M))

    fwd_a[:, 0] = 0.5 * emit_a[:, 0]
    fwd_b[:, 0] = 0.5 * emit_b[:, 0]
    scale[:, 0] = fwd_a[:, 0] + fwd_b[:, 0]
    mask = scale[:, 0] > 0
    fwd_a[mask, 0] /= scale[mask, 0]
    fwd_b[mask, 0] /= scale[mask, 0]

    for m in range(1, M):
        th = theta[m - 1]
        k = keep[m - 1]
        pred_a = k * fwd_a[:, m - 1] + th * fwd_b[:, m - 1]
        pred_b = th * fwd_a[:, m - 1] + k * fwd_b[:, m - 1]
        fwd_a[:, m] = emit_a[:, m] * pred_a
        fwd_b[:, m] = emit_b[:, m] * pred_b
        scale[:, m] = fwd_a[:, m] + fwd_b[:, m]
        mask = scale[:, m] > 0
        fwd_a[mask, m] /= scale[mask, m]
        fwd_b[mask, m] /= scale[mask, m]

    log_lik = np.sum(np.log(np.maximum(scale, 1e-300)), axis=1)

    # Backward pass (scaled)
    bwd_a = np.empty((N, M))
    bwd_b = np.empty((N, M))
    bwd_a[:, M - 1] = 1.0
    bwd_b[:, M - 1] = 1.0

    for m in range(M - 2, -1, -1):
        th = theta[m]
        k = keep[m]
        bwd_a[:, m] = k * emit_a[:, m + 1] * bwd_a[:, m + 1] + th * emit_b[:, m + 1] * bwd_b[:, m + 1]
        bwd_b[:, m] = th * emit_a[:, m + 1] * bwd_a[:, m + 1] + k * emit_b[:, m + 1] * bwd_b[:, m + 1]
        bs = bwd_a[:, m] + bwd_b[:, m]
        mask = bs > 0
        bwd_a[mask, m] /= bs[mask]
        bwd_b[mask, m] /= bs[mask]

    # Posteriors
    pa = fwd_a * bwd_a
    pb = fwd_b * bwd_b
    z = pa + pb
    posterior_a = np.where(z > 0, pa / z, 0.5)

    # Crossover probabilities
    crossover_prob = np.empty((N, M - 1))
    for m in range(M - 1):
        th = theta[m]
        k = keep[m]
        aa = fwd_a[:, m] * k * emit_a[:, m + 1] * bwd_a[:, m + 1]
        ab = fwd_a[:, m] * th * emit_b[:, m + 1] * bwd_b[:, m + 1]
        ba = fwd_b[:, m] * th * emit_a[:, m + 1] * bwd_a[:, m + 1]
        bb = fwd_b[:, m] * k * emit_b[:, m + 1] * bwd_b[:, m + 1]
        z = aa + ab + ba + bb
        crossover_prob[:, m] = np.where(z > 0, (ab + ba) / z, 0.0)

    # Viterbi
    viterbi = np.empty((N, M), dtype=int)
    da = 0.5 * emit_a[:, 0]
    db = 0.5 * emit_b[:, 0]
    ds = da + db
    mask = ds > 0
    da[mask] /= ds[mask]
    db[mask] /= ds[mask]

    trace_a = np.empty((N, M), dtype=int)
    trace_b = np.empty((N, M), dtype=int)
    trace_a[:, 0] = 0
    trace_b[:, 0] = 1

    for m in range(1, M):
        th = theta[m - 1]
        k = keep[m - 1]
        a_from_a = k * da
        a_from_b = th * db
        b_from_a = th * da
        b_from_b = k * db

        pick_a = a_from_a >= a_from_b
        new_da = np.where(pick_a, emit_a[:, m] * a_from_a, emit_a[:, m] * a_from_b)
        trace_a[:, m] = np.where(pick_a, 0, 1)

        pick_b = b_from_b >= b_from_a
        new_db = np.where(pick_b, emit_b[:, m] * b_from_b, emit_b[:, m] * b_from_a)
        trace_b[:, m] = np.where(pick_b, 1, 0)

        ds = new_da + new_db
        mask = ds > 0
        da = np.where(mask, new_da / np.maximum(ds, 1e-300), new_da)
        db = np.where(mask, new_db / np.maximum(ds, 1e-300), new_db)

    viterbi[:, M - 1] = np.where(da >= db, 1, 2)
    for m in range(M - 2, -1, -1):
        on_a = viterbi[:, m + 1] == 1
        viterbi[on_a, m] = np.where(trace_a[on_a, m + 1] == 0, 1, 2)
        viterbi[~on_a, m] = np.where(trace_b[~on_a, m + 1] == 1, 2, 1)

    return {
        "posterior_a": posterior_a,
        "viterbi": viterbi,
        "crossover_prob": crossover_prob,
        "log_lik": log_lik,
    }


def gh_haploid_hmm(
    progeny: np.ndarray,
    parent_geno: Optional[np.ndarray] = None,
    phase_known: bool = False,
    theta: Optional[np.ndarray] = None,
    error_rate: float = 0.001,
    estimate_theta: bool = True,
    max_iter: int = 200,
    tol: float = 1e-6,
    positions: Optional[np.ndarray] = None,
    marker_names: Optional[list[str]] = None,
) -> HaploidHmmResult:
    """Fit a 2-state HMM to haploid progeny genotype data.

    Parameters
    ----------
    progeny : (N, M) int array — observed alleles (0 or NaN = missing, 1-indexed)
    parent_geno : optional (2, M) phased or (1, 2M) unphased parental genotypes
    phase_known : if True, parent_geno rows are phased haplotypes
    theta : initial recombination fractions (M-1,)
    error_rate : genotyping error probability
    estimate_theta : estimate theta via EM
    max_iter : max EM iterations
    tol : convergence tolerance on log-likelihood
    positions : optional marker positions for plotting
    marker_names : optional marker names
    """
    progeny = np.asarray(progeny, dtype=int)
    progeny[np.isnan(progeny.astype(float))] = 0
    N, M = progeny.shape

    if marker_names is None:
        marker_names = [f"m{i + 1}" for i in range(M)]

    # Initialize parental haplotypes
    if parent_geno is None:
        hap_a = np.zeros(M, dtype=int)
        hap_b = np.zeros(M, dtype=int)
        for m in range(M):
            obs = progeny[:, m]
            obs = obs[obs > 0]
            if len(obs) == 0:
                hap_a[m], hap_b[m] = 1, 2
                continue
            vals, counts = np.unique(obs, return_counts=True)
            order = np.argsort(-counts)
            hap_a[m] = vals[order[0]]
            hap_b[m] = vals[order[1]] if len(vals) >= 2 else vals[order[0]]
        # Phase by LD
        for m in range(1, M):
            if hap_a[m] == hap_b[m] or hap_a[m - 1] == hap_b[m - 1]:
                continue
            both = (progeny[:, m - 1] > 0) & (progeny[:, m] > 0)
            n_aa = np.sum(
                (progeny[both, m - 1] == hap_a[m - 1]) & (progeny[both, m] == hap_a[m])
            )
            n_ab = np.sum(
                (progeny[both, m - 1] == hap_a[m - 1]) & (progeny[both, m] == hap_b[m])
            )
            if n_ab > n_aa:
                hap_a[m], hap_b[m] = hap_b[m], hap_a[m]
        phase_known = False
    elif phase_known and parent_geno.ndim == 2 and parent_geno.shape[0] == 2:
        hap_a = np.asarray(parent_geno[0], dtype=int)
        hap_b = np.asarray(parent_geno[1], dtype=int)
    else:
        pg = np.asarray(parent_geno, dtype=int).ravel()
        if len(pg) == 2 * M:
            hap_a = pg[0::2]
            hap_b = pg[1::2]
        elif len(pg) == M:
            hap_a = pg.copy()
            hap_b = pg.copy()
            phase_known = True
        else:
            raise ValueError("parent_geno must be (2, M) phased or (2*M,) unphased")

    # Initialize theta
    if theta is None:
        theta = np.full(M - 1, 0.01)
    else:
        theta = np.asarray(theta, dtype=float).copy()
    if len(theta) != M - 1:
        raise ValueError("theta must have length n_markers - 1")

    # EM loop
    need_em = estimate_theta or not phase_known
    ll_trace: list[float] = []
    converged = True
    n_iter = 0

    if need_em:
        prev_ll = -np.inf
        for it in range(1, max_iter + 1):
            n_iter = it
            raw = _haploid_fb(hap_a, hap_b, progeny, theta, error_rate)
            total_ll = float(raw["log_lik"].sum())
            ll_trace.append(total_ll)

            if total_ll - prev_ll < tol and it > 1:
                break
            if it == max_iter:
                converged = False
            prev_ll = total_ll

            # M-step: update theta
            if estimate_theta:
                theta = np.clip(raw["crossover_prob"].mean(axis=0), 1e-6, 0.5)

            # M-step: re-phase
            if not phase_known:
                vit = raw["viterbi"]
                for m in range(M):
                    a1, a2 = hap_a[m], hap_b[m]
                    if a1 == a2:
                        continue
                    obs_m = progeny[:, m]
                    on_a = (vit[:, m] == 1) & (obs_m > 0)
                    on_b = (vit[:, m] == 2) & (obs_m > 0)
                    score_curr = np.sum(obs_m[on_a] == a1) + np.sum(obs_m[on_b] == a2)
                    score_flip = np.sum(obs_m[on_a] == a2) + np.sum(obs_m[on_b] == a1)
                    if score_flip > score_curr:
                        hap_a[m], hap_b[m] = a2, a1

    # Final run
    raw = _haploid_fb(hap_a, hap_b, progeny, theta, error_rate)
    if not need_em:
        ll_trace = [float(raw["log_lik"].sum())]

    # Crossover map
    expected_xo = raw["crossover_prob"].mean(axis=0)
    crossover_map = {
        "left_marker": marker_names[:-1],
        "right_marker": marker_names[1:],
        "theta": theta.tolist(),
        "expected_crossovers": (expected_xo * N).tolist(),
        "crossover_rate": expected_xo.tolist(),
    }

    return HaploidHmmResult(
        posterior_a=raw["posterior_a"],
        viterbi=raw["viterbi"],
        crossover_prob=raw["crossover_prob"],
        log_lik=raw["log_lik"],
        theta=theta,
        hap_a=hap_a,
        hap_b=hap_b,
        crossover_map=crossover_map,
        n_progeny=N,
        n_markers=M,
        positions=positions,
        marker_names=marker_names,
        error_rate=error_rate,
        converged=converged,
        n_iter=n_iter,
        ll_trace=ll_trace,
    )


def gh_simulate_cross(
    n_progeny: int,
    n_markers: int,
    n_alleles: int = 2,
    theta: float | np.ndarray = 0.02,
    error_rate: float = 0.0,
    missing_rate: float = 0.0,
    rng: Optional[np.random.Generator] = None,
) -> dict:
    """Simulate a haploid cross.

    Returns dict with keys: progeny, parent_geno, true_haplotypes,
    true_theta, crossover_count.
    """
    if rng is None:
        rng = np.random.default_rng()

    if np.isscalar(theta):
        theta_vec = np.full(n_markers - 1, theta)
    else:
        theta_vec = np.asarray(theta, dtype=float)

    # Parental haplotypes
    hap_a = rng.integers(1, n_alleles + 1, size=n_markers)
    hap_b = np.empty(n_markers, dtype=int)
    for m in range(n_markers):
        others = [a for a in range(1, n_alleles + 1) if a != hap_a[m]]
        hap_b[m] = rng.choice(others) if others else hap_a[m]

    parent_geno = np.stack([hap_a, hap_b])

    # Generate progeny
    true_hap = np.empty((n_progeny, n_markers), dtype=int)
    progeny = np.empty((n_progeny, n_markers), dtype=int)

    for i in range(n_progeny):
        state = rng.integers(1, 3)  # 1 or 2
        true_hap[i, 0] = state
        for m in range(1, n_markers):
            if rng.random() < theta_vec[m - 1]:
                state = 3 - state
            true_hap[i, m] = state

    # Observed alleles
    for i in range(n_progeny):
        for m in range(n_markers):
            if rng.random() < missing_rate:
                progeny[i, m] = 0
            elif rng.random() < error_rate:
                progeny[i, m] = rng.integers(1, n_alleles + 1)
            else:
                progeny[i, m] = hap_a[m] if true_hap[i, m] == 1 else hap_b[m]

    crossover_count = np.sum(np.abs(np.diff(true_hap, axis=1)) > 0, axis=1)

    return {
        "progeny": progeny,
        "parent_geno": parent_geno,
        "true_haplotypes": true_hap,
        "true_theta": theta_vec,
        "crossover_count": crossover_count,
    }
