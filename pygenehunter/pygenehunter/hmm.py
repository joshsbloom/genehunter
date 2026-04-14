"""Lander-Green HMM for pedigree linkage analysis.

Pure Python/NumPy reimplementation of the Lander-Green algorithm
as used in GeneHunter (Kruglyak et al., 1996).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Union

import numpy as np

from ._formats import cm_to_theta, read_locus_file, read_pedigree_file
from ._types import GeneticMap

MAX_BITS = 24
MAX_FOUNDER_SLOTS = 64


@dataclass
class HmmResult:
    """Result of Lander-Green HMM computation."""

    emission: np.ndarray  # (n_markers, n_states)
    forward: np.ndarray
    backward: np.ndarray
    posterior: np.ndarray
    viterbi_path: np.ndarray  # (n_markers,) int, 0-indexed
    log_likelihood: float
    scale_factors: np.ndarray
    n_bits: int
    n_states: int
    pedigree: dict
    markers: list[str]
    distances: list[float]

    def __repr__(self) -> str:
        n_ind = len(self.pedigree["ind_id"])
        n_founders = n_ind - self.n_bits // 2
        n_nf = self.n_bits // 2
        lines = [
            "HmmResult (Lander-Green)",
            f"  Individuals: {n_ind} ({n_founders} founders, {n_nf} non-founders)",
            f"  Inheritance bits: {self.n_bits}",
            f"  States: {self.n_states}",
            f"  Markers: {len(self.markers)}",
            f"  Log-likelihood: {self.log_likelihood:.4f}",
        ]
        path_str = " -> ".join(str(v) for v in self.viterbi_path[:6])
        lines.append(f"  Viterbi path: {path_str}")
        if len(self.viterbi_path) > 6:
            lines.append("    ...")
        return "\n".join(lines)


def prepare_pedigree(ped: dict, n_markers: int) -> dict:
    """Prepare pedigree arrays for the HMM.

    Topologically sorts individuals (parents before children),
    assigns founder indices and non-founder bit positions.
    """
    ids = [str(x) for x in ped["ind_id"]]
    n = len(ids)
    father_id = [str(x) for x in ped["father_id"]]
    mother_id = [str(x) for x in ped["mother_id"]]

    id_to_idx = {v: i for i, v in enumerate(ids)}

    father_idx = np.array(
        [id_to_idx.get(f, -1) if f != "0" else -1 for f in father_id], dtype=int
    )
    mother_idx = np.array(
        [id_to_idx.get(m, -1) if m != "0" else -1 for m in mother_id], dtype=int
    )
    is_founder = np.array(
        [1 if (father_id[i] == "0" or father_id[i] not in id_to_idx) else 0 for i in range(n)],
        dtype=int,
    )

    # Topological sort
    order = []
    placed = [False] * n
    for i in range(n):
        if is_founder[i]:
            order.append(i)
            placed[i] = True
    changed = True
    while changed:
        changed = False
        for i in range(n):
            if placed[i]:
                continue
            dad = father_idx[i]
            mom = mother_idx[i]
            if dad >= 0 and mom >= 0 and placed[dad] and placed[mom]:
                order.append(i)
                placed[i] = True
                changed = True
    if len(order) != n:
        raise ValueError("Could not topologically sort pedigree")

    # Reorder
    new_ids = [ids[i] for i in order]
    new_father = [father_id[i] for i in order]
    new_mother = [mother_id[i] for i in order]

    id_to_new = {v: i for i, v in enumerate(new_ids)}
    father_idx = np.array(
        [id_to_new.get(f, -1) if f != "0" else -1 for f in new_father], dtype=int
    )
    mother_idx = np.array(
        [id_to_new.get(m, -1) if m != "0" else -1 for m in new_mother], dtype=int
    )
    is_founder = np.array(
        [1 if (new_father[i] == "0" or new_father[i] not in id_to_new) else 0 for i in range(n)],
        dtype=int,
    )

    founder_idx = np.full(n, -1, dtype=int)
    nf_bit = np.full(n, -1, dtype=int)
    fi, ni = 0, 0
    for i in range(n):
        if is_founder[i]:
            founder_idx[i] = fi
            fi += 1
        else:
            nf_bit[i] = ni
            ni += 1

    # Extract genotype matrix (n_ind x 2*n_markers)
    geno = np.zeros((n, 2 * n_markers), dtype=int)
    for m in range(n_markers):
        k1 = f"marker{m + 1}_1"
        k2 = f"marker{m + 1}_2"
        if k1 in ped and k2 in ped:
            for new_i, orig_i in enumerate(order):
                geno[new_i, 2 * m] = int(ped[k1][orig_i])
                geno[new_i, 2 * m + 1] = int(ped[k2][orig_i])

    # Reorder ped dict
    reordered = {}
    for key in ped:
        reordered[key] = np.array([ped[key][i] for i in order])

    return {
        "father": father_idx,
        "mother": mother_idx,
        "is_founder": is_founder,
        "founder_idx": founder_idx,
        "nf_bit": nf_bit,
        "geno": geno,
        "ped": reordered,
    }


def _trace_alleles(iv, n_ind, father, mother, is_founder, founder_idx, nf_bit):
    """Trace allele sources through the pedigree for a given inheritance vector."""
    source_pat = np.empty(n_ind, dtype=int)
    source_mat = np.empty(n_ind, dtype=int)
    for i in range(n_ind):
        if is_founder[i]:
            source_pat[i] = founder_idx[i] * 2
            source_mat[i] = founder_idx[i] * 2 + 1
        else:
            bit = nf_bit[i]
            pat_choice = (iv >> (2 * bit)) & 1
            mat_choice = (iv >> (2 * bit + 1)) & 1
            dad = father[i]
            mom = mother[i]
            source_pat[i] = source_mat[dad] if pat_choice else source_pat[dad]
            source_mat[i] = source_mat[mom] if mat_choice else source_pat[mom]
    return source_pat, source_mat


def _enumerate_alleles(slot, n_slots, n_alleles, freqs, assignment,
                       n_cons, cs_a, cs_b, co_a, co_b):
    """Recursively enumerate consistent founder allele assignments."""
    if slot == n_slots:
        prob = 1.0
        for s in range(n_slots):
            prob *= freqs[assignment[s]]
        return prob

    total = 0.0
    for a in range(n_alleles):
        assignment[slot] = a
        ok = True
        for c in range(n_cons):
            sa, sb = cs_a[c], cs_b[c]
            if sa != slot and sb != slot:
                continue
            other = sb if sa == slot else sa
            if assignment[other] < 0:
                oa, ob = co_a[c], co_b[c]
                if a != oa and a != ob:
                    ok = False
                    break
            else:
                ga = assignment[sa]
                gb = assignment[sb]
                oa, ob = co_a[c], co_b[c]
                if not ((ga == oa and gb == ob) or (ga == ob and gb == oa)):
                    ok = False
                    break
        if ok:
            total += _enumerate_alleles(
                slot + 1, n_slots, n_alleles, freqs, assignment,
                n_cons, cs_a, cs_b, co_a, co_b
            )
    assignment[slot] = -1
    return total


def _emission_one(iv, marker, n_ind, n_founders, father, mother,
                  is_founder, founder_idx, nf_bit, geno, n_markers,
                  n_alleles, allele_freqs):
    """Compute emission probability for one IV at one marker."""
    source_pat, source_mat = _trace_alleles(
        iv, n_ind, father, mother, is_founder, founder_idx, nf_bit
    )

    # Build constraints
    cs_a, cs_b, co_a, co_b = [], [], [], []
    for i in range(n_ind):
        a1 = geno[i, 2 * marker]
        a2 = geno[i, 2 * marker + 1]
        if a1 == 0 or a2 == 0:
            continue
        cs_a.append(source_pat[i])
        cs_b.append(source_mat[i])
        co_a.append(a1 - 1)  # 0-index
        co_b.append(a2 - 1)

    n_cons = len(cs_a)
    if n_cons == 0:
        return 1.0

    # Identify constrained slots
    n_slots = 2 * n_founders
    slot_used = [False] * n_slots
    for c in range(n_cons):
        slot_used[cs_a[c]] = True
        slot_used[cs_b[c]] = True

    slot_map = [-1] * n_slots
    n_cslots = 0
    for s in range(n_slots):
        if slot_used[s]:
            slot_map[s] = n_cslots
            n_cslots += 1

    rcs_a = [slot_map[cs_a[c]] for c in range(n_cons)]
    rcs_b = [slot_map[cs_b[c]] for c in range(n_cons)]

    assignment = [-1] * n_cslots
    return _enumerate_alleles(
        0, n_cslots, n_alleles, allele_freqs, assignment,
        n_cons, rcs_a, rcs_b, co_a, co_b
    )


def _sum_butterfly(vec, n_states, n_bits, theta_val):
    """Apply butterfly transition (Walsh-Hadamard) for sum-product."""
    keep = 1.0 - theta_val
    for j in range(n_bits):
        mask = 1 << j
        for v in range(n_states):
            if v & mask:
                continue
            v1 = v | mask
            a, b = vec[v], vec[v1]
            vec[v] = keep * a + theta_val * b
            vec[v1] = theta_val * a + keep * b


def _max_butterfly(vec, n_states, n_bits, theta_val):
    """Viterbi butterfly: max instead of sum, with traceback."""
    keep = 1.0 - theta_val
    recomb = np.zeros((n_bits, n_states), dtype=int)
    for j in range(n_bits):
        mask = 1 << j
        old = vec.copy()
        for v in range(n_states):
            partner = v ^ mask
            same = keep * old[v]
            flipped = theta_val * old[partner]
            if same >= flipped:
                vec[v] = same
                recomb[j, v] = 0
            else:
                vec[v] = flipped
                recomb[j, v] = 1
    return recomb


def _viterbi_predecessor(v, n_bits, recomb):
    """Recover predecessor state from Viterbi traceback."""
    s = v
    for j in range(n_bits - 1, -1, -1):
        if recomb[j, s]:
            s ^= (1 << j)
    return s


def gh_hmm(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    n_markers: Optional[int] = None,
    ped_id: Optional[str] = None,
) -> HmmResult:
    """Run the Lander-Green HMM on a pedigree.

    Parameters
    ----------
    locus_file : path to LINKAGE locus file, or a GeneticMap object
    pedigree_file : path to LINKAGE pedigree file, or a pedigree dict
    n_markers : number of markers (inferred if not given)
    ped_id : which family to analyse (default: first)
    """
    # Resolve inputs
    if isinstance(locus_file, GeneticMap):
        genetic_map = locus_file
    else:
        genetic_map = read_locus_file(locus_file)

    n_mk = len(genetic_map.markers)
    if n_markers is None:
        n_markers = n_mk

    if isinstance(pedigree_file, dict):
        ped = pedigree_file
    else:
        ped = read_pedigree_file(pedigree_file, n_markers=n_mk)

    # Select one family
    families = list(dict.fromkeys(ped["ped_id"]))
    if ped_id is None:
        ped_id = families[0]
    mask = ped["ped_id"] == str(ped_id)
    sub_ped = {k: v[mask] for k, v in ped.items()}

    # Prepare pedigree
    prep = prepare_pedigree(sub_ped, n_mk)
    n_ind = len(prep["father"])

    # Allele frequencies and theta
    allele_freqs_list = [m.allele_freqs for m in genetic_map.markers]
    n_alleles_vec = [len(f) for f in allele_freqs_list]
    theta = cm_to_theta(np.array(genetic_map.distances))

    # Count founders
    n_founders = int(prep["is_founder"].sum())
    n_nf = n_ind - n_founders
    n_bits = 2 * n_nf
    if n_bits > MAX_BITS:
        raise ValueError(f"Pedigree too large: {n_bits} bits (max {MAX_BITS})")
    n_states = 1 << n_bits

    # Compute emission matrix
    emission = np.empty((n_mk, n_states))
    for m in range(n_mk):
        na = n_alleles_vec[m]
        freqs = allele_freqs_list[m]
        for v in range(n_states):
            emission[m, v] = _emission_one(
                v, m, n_ind, n_founders,
                prep["father"], prep["mother"],
                prep["is_founder"], prep["founder_idx"], prep["nf_bit"],
                prep["geno"], n_mk, na, freqs,
            )

    # Forward pass
    forward = np.empty((n_mk, n_states))
    scale_factors = np.empty(n_mk)

    fwd_vec = emission[0].copy()
    s = fwd_vec.sum()
    if s > 0:
        fwd_vec /= s
    scale_factors[0] = s
    forward[0] = fwd_vec.copy()

    for m in range(1, n_mk):
        _sum_butterfly(fwd_vec, n_states, n_bits, float(theta[m - 1]))
        fwd_vec *= emission[m]
        s = fwd_vec.sum()
        if s > 0:
            fwd_vec /= s
        scale_factors[m] = s
        forward[m] = fwd_vec.copy()

    # Backward pass
    backward = np.empty((n_mk, n_states))
    bwd_vec = np.ones(n_states)
    s = bwd_vec.sum()
    if s > 0:
        bwd_vec /= s
    backward[n_mk - 1] = bwd_vec.copy()

    for m in range(n_mk - 2, -1, -1):
        bwd_vec *= emission[m + 1]
        _sum_butterfly(bwd_vec, n_states, n_bits, float(theta[m]))
        s = bwd_vec.sum()
        if s > 0:
            bwd_vec /= s
        backward[m] = bwd_vec.copy()

    # Posterior
    posterior = forward * backward
    row_sums = posterior.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    posterior /= row_sums

    # Log-likelihood
    log_lik = np.sum(np.log(np.maximum(scale_factors, 1e-300)))

    # Viterbi
    delta = emission[0].copy()
    s = delta.sum()
    if s > 0:
        delta /= s

    all_recomb = []
    for m in range(1, n_mk):
        recomb = _max_butterfly(delta, n_states, n_bits, float(theta[m - 1]))
        all_recomb.append(recomb)
        delta *= emission[m]
        s = delta.sum()
        if s > 0:
            delta /= s

    viterbi_path = np.empty(n_mk, dtype=int)
    viterbi_path[n_mk - 1] = int(np.argmax(delta))

    for m in range(n_mk - 2, -1, -1):
        cur = viterbi_path[m + 1]
        pred = _viterbi_predecessor(cur, n_bits, all_recomb[m])
        viterbi_path[m] = pred

    marker_names = [m.name for m in genetic_map.markers]

    return HmmResult(
        emission=emission,
        forward=forward,
        backward=backward,
        posterior=posterior,
        viterbi_path=viterbi_path,
        log_likelihood=float(log_lik),
        scale_factors=scale_factors,
        n_bits=n_bits,
        n_states=n_states,
        pedigree=prep["ped"],
        markers=marker_names,
        distances=list(genetic_map.distances),
    )


def gh_ibd_states(hmm: HmmResult, ind1: str, ind2: str) -> dict:
    """Compute IBD sharing probabilities between two individuals."""
    ped = hmm.pedigree
    ids = [str(x) for x in ped["ind_id"]]
    father_id = [str(x) for x in ped["father_id"]]

    id_to_idx = {v: i for i, v in enumerate(ids)}
    is_founder = [f == "0" or f not in id_to_idx for f in father_id]

    i1 = id_to_idx.get(str(ind1))
    i2 = id_to_idx.get(str(ind2))
    if i1 is None:
        raise ValueError(f"Individual {ind1} not found")
    if i2 is None:
        raise ValueError(f"Individual {ind2} not found")
    if is_founder[i1] or is_founder[i2]:
        raise ValueError("IBD states are defined for non-founders only")

    # Re-prepare to get bit positions
    n_markers = len(hmm.markers)
    prep = prepare_pedigree(ped, n_markers)

    bit1 = prep["nf_bit"][id_to_idx.get(str(ind1))]
    bit2 = prep["nf_bit"][id_to_idx.get(str(ind2))]

    n_states = hmm.n_states
    ibd0 = np.zeros(n_markers)
    ibd1 = np.zeros(n_markers)
    ibd2 = np.zeros(n_markers)

    for m in range(n_markers):
        for v in range(n_states):
            p = hmm.posterior[m, v]
            if p < 1e-15:
                continue
            pat1 = (v >> (2 * bit1)) & 1
            mat1 = (v >> (2 * bit1 + 1)) & 1
            pat2 = (v >> (2 * bit2)) & 1
            mat2 = (v >> (2 * bit2 + 1)) & 1
            shared = (pat1 == pat2) + (mat1 == mat2)
            if shared == 0:
                ibd0[m] += p
            elif shared == 1:
                ibd1[m] += p
            else:
                ibd2[m] += p

    return {
        "marker": hmm.markers,
        "ibd0": ibd0,
        "ibd1": ibd1,
        "ibd2": ibd2,
    }


def gh_decode_iv(hmm: HmmResult, marker: int = 0, iv: Optional[int] = None) -> dict:
    """Decode inheritance vector into haplotype assignments.

    Parameters
    ----------
    hmm : HmmResult
    marker : 0-indexed marker index
    iv : inheritance vector (0-indexed). If None, uses Viterbi path.
    """
    if iv is None:
        iv = int(hmm.viterbi_path[marker])

    ped = hmm.pedigree
    n_markers = len(hmm.markers)
    prep = prepare_pedigree(ped, n_markers)
    ids = [str(x) for x in prep["ped"]["ind_id"]]
    n = len(ids)

    source_pat = np.empty(n, dtype=int)
    source_mat = np.empty(n, dtype=int)
    for i in range(n):
        if prep["is_founder"][i]:
            source_pat[i] = prep["founder_idx"][i] * 2
            source_mat[i] = prep["founder_idx"][i] * 2 + 1
        else:
            bit = prep["nf_bit"][i]
            pat_choice = (iv >> (2 * bit)) & 1
            mat_choice = (iv >> (2 * bit + 1)) & 1
            dad = prep["father"][i]
            mom = prep["mother"][i]
            source_pat[i] = source_mat[dad] if pat_choice else source_pat[dad]
            source_mat[i] = source_mat[mom] if mat_choice else source_pat[mom]

    founders = [ids[i] for i in range(n) if prep["is_founder"][i]]
    slot_labels = []
    for f in founders:
        slot_labels.extend([f"{f}_pat", f"{f}_mat"])

    return {
        "ind_id": ids,
        "paternal_source": [slot_labels[source_pat[i]] for i in range(n)],
        "maternal_source": [slot_labels[source_mat[i]] for i in range(n)],
    }


def gh_genotype_probs(hmm: HmmResult, individual: str) -> dict:
    """Compute per-marker allele-source probabilities for a non-founder.

    For each marker, sums over inheritance vectors weighted by posterior
    probability to compute the probability of each (paternal_source,
    maternal_source) pair, where sources are founder allele slot labels.

    Also resolves observed alleles: for any genotyped individual in the
    pedigree, the alleles carried on each source slot can be determined.

    Parameters
    ----------
    hmm : HmmResult from gh_hmm()
    individual : ID of the non-founder individual

    Returns
    -------
    Dict with:
      'markers' : list of marker names
      'source_probs' : list of dicts (one per marker), keys are
          "slot_pat/slot_mat" strings, values are posterior probabilities
      'allele_probs' : list of dicts (one per marker), keys are
          "a_pat/a_mat" strings (observed allele pairs), values are
          posterior probabilities. Empty if alleles can't be resolved.
    """
    ped = hmm.pedigree
    n_markers = len(hmm.markers)
    prep = prepare_pedigree(ped, n_markers)
    ids = [str(x) for x in prep["ped"]["ind_id"]]

    idx = None
    for i, x in enumerate(ids):
        if x == str(individual):
            idx = i
            break
    if idx is None:
        raise ValueError(f"Individual {individual} not found")
    if prep["is_founder"][idx]:
        raise ValueError("Genotype probs are for non-founders only")

    n_ind = len(prep["father"])
    n_states = hmm.n_states
    geno = prep["geno"]

    # Build founder allele slot labels
    founders = [ids[i] for i in range(n_ind) if prep["is_founder"][i]]
    slot_labels = []
    for f in founders:
        slot_labels.extend([f"{f}_pat", f"{f}_mat"])

    source_probs_list = []
    allele_probs_list = []

    for m in range(n_markers):
        src_probs: dict[str, float] = {}
        allele_probs: dict[str, float] = {}

        # Build a lookup: for each founder allele slot, find the allele
        # by checking all genotyped individuals
        # For each IV, trace sources for all individuals, then find
        # which allele a genotyped individual carries from each slot
        for v in range(n_states):
            p = hmm.posterior[m, v]
            if p < 1e-15:
                continue

            source_pat, source_mat = _trace_alleles(
                v, n_ind, prep["father"], prep["mother"],
                prep["is_founder"], prep["founder_idx"], prep["nf_bit"]
            )

            sp = int(source_pat[idx])
            sm = int(source_mat[idx])
            src_key = f"{slot_labels[sp]}/{slot_labels[sm]}"
            src_probs[src_key] = src_probs.get(src_key, 0.0) + p

            # Try to resolve alleles from any genotyped individual
            # who carries these source slots
            allele_p, allele_m = 0, 0
            for i in range(n_ind):
                a1 = int(geno[i, 2 * m])
                a2 = int(geno[i, 2 * m + 1])
                if a1 == 0 or a2 == 0:
                    continue
                si_p = int(source_pat[i])
                si_m = int(source_mat[i])
                # If this individual's paternal source matches our target
                if si_p == sp and allele_p == 0:
                    allele_p = a1  # convention: first allele = paternal
                if si_m == sp and allele_p == 0:
                    allele_p = a2
                if si_p == sm and allele_m == 0:
                    allele_m = a1
                if si_m == sm and allele_m == 0:
                    allele_m = a2
                if allele_p and allele_m:
                    break

            if allele_p and allele_m:
                a_key = f"{allele_p}/{allele_m}"
                allele_probs[a_key] = allele_probs.get(a_key, 0.0) + p

        source_probs_list.append(src_probs)
        allele_probs_list.append(allele_probs)

    return {
        "markers": hmm.markers,
        "source_probs": source_probs_list,
        "allele_probs": allele_probs_list,
    }
