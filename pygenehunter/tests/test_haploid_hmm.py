"""Tests for haploid progeny HMM."""

import numpy as np
import pytest

from pygenehunter import gh_simulate_cross, gh_haploid_hmm


def test_simulate_and_fit():
    rng = np.random.default_rng(42)
    sim = gh_simulate_cross(
        n_progeny=100,
        n_markers=200,
        n_alleles=2,
        theta=0.02,
        error_rate=0.005,
        missing_rate=0.2,
        rng=rng,
    )
    assert sim["progeny"].shape == (100, 200)
    assert sim["parent_geno"].shape == (2, 200)

    fit = gh_haploid_hmm(
        sim["progeny"],
        parent_geno=sim["parent_geno"],
        phase_known=True,
        error_rate=0.005,
        estimate_theta=True,
    )

    assert fit.n_progeny == 100
    assert fit.n_markers == 200
    assert fit.posterior_a.shape == (100, 200)
    assert fit.viterbi.shape == (100, 200)

    # Viterbi accuracy should be high
    correct = np.sum(fit.viterbi == sim["true_haplotypes"])
    accuracy = correct / fit.viterbi.size
    assert accuracy > 0.95, f"Accuracy {accuracy:.3f} too low"


def test_simulate_no_missing():
    rng = np.random.default_rng(123)
    sim = gh_simulate_cross(
        n_progeny=50, n_markers=100, theta=0.01, rng=rng
    )
    fit = gh_haploid_hmm(
        sim["progeny"],
        parent_geno=sim["parent_geno"],
        phase_known=True,
    )
    correct = np.sum(fit.viterbi == sim["true_haplotypes"])
    accuracy = correct / fit.viterbi.size
    assert accuracy > 0.98


def test_phase_estimation():
    rng = np.random.default_rng(999)
    sim = gh_simulate_cross(
        n_progeny=200, n_markers=50, theta=0.02, rng=rng
    )
    # Don't provide parental genotypes — let EM infer them
    fit = gh_haploid_hmm(
        sim["progeny"],
        parent_geno=None,
        phase_known=False,
        estimate_theta=True,
    )
    # With enough progeny, accuracy should still be good.
    # Labels A/B are arbitrary when phase is unknown, so check both orientations.
    correct = np.sum(fit.viterbi == sim["true_haplotypes"])
    flipped = np.sum((3 - fit.viterbi) == sim["true_haplotypes"])
    accuracy = max(correct, flipped) / fit.viterbi.size
    assert accuracy > 0.90, f"Phase estimation accuracy {accuracy:.3f} too low"
