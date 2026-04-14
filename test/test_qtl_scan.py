#!/usr/bin/env python3
"""Test QTL scans using pygenehunter.

Simulates sib-pair families with a quantitative trait linked to a
QTL at marker 5 on a 10-marker map.  Runs:
  1. Multipoint linkage scan (LOD + NPL) via gh_run
  2. Single-point analysis via gh_run
  3. Variance components via gh_run
Plots all results to a multi-panel PDF.
"""

import os
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np

from pygenehunter import gh_run, gh_find, cm_to_theta
from pygenehunter._parsers import parse_scan_output

# ----- Parameters -----
np.random.seed(12345)
n_fam = 30
n_sibs = 4
n_markers = 10
theta_map = np.full(n_markers - 1, 0.10)
qtl_pos = 5       # QTL at marker 5 (0-indexed: 4)
qtl_effect = 3.0
noise_sd = 2.0

# ----- Find GH binary -----
gh_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "..", "cgenehunter/GH-V2.1_r2", "gh")
if not os.path.exists(gh_path):
    try:
        gh_path = str(gh_find())
    except FileNotFoundError:
        raise SystemExit("GeneHunter binary not found")
print(f"Using gh: {gh_path}")


# ----- Simulate families -----
def simulate_offspring_haplotype(h1, h2, theta, rng):
    M = len(h1)
    state = rng.integers(0, 2)  # 0 or 1
    out = np.empty(M, dtype=int)
    out[0] = h1[0] if state == 0 else h2[0]
    for m in range(1, M):
        if rng.random() < theta[m - 1]:
            state = 1 - state
        out[m] = h1[m] if state == 0 else h2[m]
    return out


rng = np.random.default_rng(12345)

ped_ids, ind_ids, father_ids, mother_ids = [], [], [], []
sex_col, aff_col = [], []
geno_rows = []
trait_vals = []

for fam in range(1, n_fam + 1):
    fam_name = f"fam{fam}"
    # Parental haplotypes
    fh1 = rng.integers(1, 3, size=n_markers)
    fh2 = rng.integers(1, 3, size=n_markers)
    mh1 = rng.integers(1, 3, size=n_markers)
    mh2 = rng.integers(1, 3, size=n_markers)

    # Parents: ungenotyped founders
    for p_idx, sex in [(1, 1), (2, 2)]:
        ped_ids.append(fam_name)
        ind_ids.append(str(p_idx))
        father_ids.append("0")
        mother_ids.append("0")
        sex_col.append(sex)
        aff_col.append(0)
        geno_rows.append(np.zeros(2 * n_markers, dtype=int))
        trait_vals.append(None)

    # Children
    for sib in range(n_sibs):
        child_pat = simulate_offspring_haplotype(fh1, fh2, theta_map, rng)
        child_mat = simulate_offspring_haplotype(mh1, mh2, theta_map, rng)

        geno = np.empty(2 * n_markers, dtype=int)
        for m in range(n_markers):
            geno[2 * m] = child_pat[m]
            geno[2 * m + 1] = child_mat[m]

        # QTL dose at marker position (1-indexed marker qtl_pos)
        qtl_dose = int(child_pat[qtl_pos - 1] == 2) + int(child_mat[qtl_pos - 1] == 2)
        phenotype = qtl_dose * qtl_effect + rng.normal(scale=noise_sd)
        affected = 2 if qtl_dose >= 1 else 1

        ped_ids.append(fam_name)
        ind_ids.append(str(10 + sib + 1))
        father_ids.append("1")
        mother_ids.append("2")
        sex_col.append(rng.integers(1, 3))
        aff_col.append(affected)
        geno_rows.append(geno)
        trait_vals.append(phenotype)

n_ind = len(ped_ids)
print(f"Data: {n_fam} families, {n_ind} individuals, {n_markers} markers")


# ----- Write LINKAGE files -----
workdir = tempfile.mkdtemp(prefix="pyqtl_test_")
locus_file = os.path.join(workdir, "loci.dat")
ped_file = os.path.join(workdir, "ped.pre")

# Locus file: disease + 10 markers + 1 phenotype = 12 loci
n_loci = 1 + n_markers + 1
locus_lines = [
    f"{n_loci} 0 0 5",
    "0 0.0 0.0 0",
    " ".join(str(i) for i in range(1, n_loci + 1)),
    # Disease locus (type 1)
    "1 2",
    "0.99 0.01",
    "1",
    "0.001 0.999 0.999",
]
# Marker loci (type 3)
for m in range(1, n_markers + 1):
    locus_lines.append(f"3 2 # m{m}")
    locus_lines.append("0.5000 0.5000")
# Phenotype locus (type 0) — 5 skip lines after header
locus_lines.extend(["0 2 # qtl_trait", "0 0", "0", "0 0 0", "0", "0"])
# Recombination
thetas = cm_to_theta(np.full(n_markers - 1, 10.0))
all_thetas = np.concatenate([[0.5], thetas, [0.5]])
locus_lines.append("0 0")
locus_lines.append(" ".join(f"{t:.6f}" for t in all_thetas))
locus_lines.append("1 0.1 0.45")

Path(locus_file).write_text("\n".join(locus_lines) + "\n")

# Pedigree file
ped_lines = []
for i in range(n_ind):
    geno_str = " ".join(str(int(g)) for g in geno_rows[i])
    pheno_str = "-" if trait_vals[i] is None else f"{trait_vals[i]:.2f}"
    ped_lines.append(
        f"{ped_ids[i]}\t{ind_ids[i]}\t{father_ids[i]}\t{mother_ids[i]}\t"
        f"{sex_col[i]}\t{aff_col[i]}\t{geno_str}\t{pheno_str}"
    )
Path(ped_file).write_text("\n".join(ped_lines) + "\n")


# ----- 1. Multipoint linkage scan -----
print("\n=== Multipoint Linkage Scan ===")
scan_out = gh_run(
    [f"load markers {locus_file}", "increment steps 5",
     f"scan pedigrees {ped_file}", "total stat"],
    workdir=workdir, gh_path=gh_path,
)
scan_results = parse_scan_output(scan_out, section="total")
scan_df = scan_results[0] if scan_results else None
if scan_df:
    # Convert Morgans to cM
    scan_df["position"] = [p * 100 for p in scan_df["position"]]
    max_lod = max(scan_df["lod_score"])
    max_pos = scan_df["position"][scan_df["lod_score"].index(max_lod)]
    print(f"  Positions: {len(scan_df['position'])}")
    print(f"  Max LOD: {max_lod:.3f} at {max_pos:.1f} cM")
    max_npl = max(scan_df["npl_score"])
    print(f"  Max NPL: {max_npl:.3f}")
else:
    print("  No scan results parsed.")


# ----- 2. Single-point analysis -----
print("\n=== Single-Point Analysis ===")
sp_out = gh_run(
    [f"load markers {locus_file}", "single point on",
     f"scan pedigrees {ped_file}", "total stat"],
    workdir=workdir, gh_path=gh_path,
)
sp_results = parse_scan_output(sp_out, section="total")
sp_df = sp_results[0] if sp_results else None
if sp_df:
    lods = sp_df["lod_score"]
    best = lods.index(max(lods))
    marker_names = sp_df.get("marker", [f"m{i+1}" for i in range(len(lods))])
    print(f"  Markers: {len(lods)}")
    print(f"  Max LOD: {max(lods):.3f} at {marker_names[best]}")
else:
    print("  No single-point results parsed.")


# ----- 3. Variance Components -----
print("\n=== Variance Components QTL ===")
vc_out_file = os.path.join(workdir, "vc.out")
vc_corr_file = os.path.join(workdir, "corr.out")
vc_out = gh_run(
    [f"load markers {locus_file}", "increment steps 5",
     f"scan pedigrees {ped_file}", "total stat",
     "variance components", "y", "y", vc_out_file, vc_corr_file, "n"],
    workdir=workdir, gh_path=gh_path,
)

vc_df = None
if os.path.exists(vc_out_file):
    vc_raw = Path(vc_out_file).read_text().splitlines()
    if len(vc_raw) > 1:
        pos_vc, lod_vc = [], []
        for line in vc_raw[1:]:
            fields = line.split()
            if len(fields) >= 2:
                try:
                    pos_vc.append(float(fields[0]) * 100)  # Morgans -> cM
                    lod_vc.append(float(fields[1]))
                except ValueError:
                    continue
        if pos_vc:
            vc_df = {"position": pos_vc, "lod": lod_vc}

if vc_df:
    max_lod = max(vc_df["lod"])
    max_pos = vc_df["position"][vc_df["lod"].index(max_lod)]
    print(f"  Positions: {len(vc_df['position'])}")
    print(f"  Max LOD: {max_lod:.3f} at {max_pos:.1f} cM")
else:
    print("  No VC results parsed.")
    vc_errs = [l for l in vc_out if "error" in l.lower()]
    if vc_errs:
        print(f"  Errors: {vc_errs[0]}")


# ----- Plot -----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

qtl_cm = (qtl_pos - 1) * 10  # marker 5 at 40 cM

fig, axes = plt.subplots(3, 2, figsize=(12, 10))

# Panel 1: Multipoint LOD
ax = axes[0, 0]
if scan_df:
    ax.plot(scan_df["position"], scan_df["lod_score"], lw=2, color="steelblue")
    ax.axvline(qtl_cm, color="red", ls="--", lw=1.5, label="True QTL")
    ax.axhline(0, color="grey", ls=":", alpha=0.5)
    ax.legend(fontsize=8)
ax.set_xlabel("Position (cM)")
ax.set_ylabel("LOD Score")
ax.set_title("Multipoint LOD Score")

# Panel 2: Multipoint NPL
ax = axes[0, 1]
if scan_df:
    ax.plot(scan_df["position"], scan_df["npl_score"], lw=2, color="darkorange")
    ax.axvline(qtl_cm, color="red", ls="--", lw=1.5)
    ax.axhline(0, color="grey", ls=":", alpha=0.5)
ax.set_xlabel("Position (cM)")
ax.set_ylabel("NPL Score")
ax.set_title("Multipoint NPL Score")

# Panel 3: Single-point LOD
ax = axes[1, 0]
if sp_df:
    markers = sp_df.get("marker", [f"m{i+1}" for i in range(len(sp_df["lod_score"]))])
    x = np.arange(len(markers))
    ax.bar(x, sp_df["lod_score"], color="steelblue")
    ax.set_xticks(x)
    ax.set_xticklabels(markers, rotation=45, fontsize=8)
    ax.axhline(0, color="grey", ls=":", alpha=0.5)
ax.set_ylabel("LOD Score")
ax.set_title("Single-Point LOD")

# Panel 4: Information content
ax = axes[1, 1]
if scan_df:
    ax.plot(scan_df["position"], scan_df["information"], lw=2, color="#2ca02c")
    ax.axvline(qtl_cm, color="red", ls="--", lw=1.5)
    ax.set_ylim(0, 1)
ax.set_xlabel("Position (cM)")
ax.set_ylabel("Information Content")
ax.set_title("Information Content")

# Panel 5: placeholder (H-E not available)
ax = axes[2, 0]
ax.text(0.5, 0.5, "Haseman-Elston\nnot available\n(GH internal error)",
        ha="center", va="center", fontsize=12, color="grey")
ax.set_axis_off()

# Panel 6: Variance Components LOD
ax = axes[2, 1]
if vc_df:
    ax.plot(vc_df["position"], vc_df["lod"], lw=2, color="#d62728")
    ax.axvline(qtl_cm, color="red", ls="--", lw=1.5)
    ax.axhline(0, color="grey", ls=":", alpha=0.5)
ax.set_xlabel("Position (cM)")
ax.set_ylabel("LOD Score")
ax.set_title("Variance Components QTL LOD")

fig.suptitle(f"QTL Scan Test — {n_fam} families, {n_markers} markers, "
             f"QTL at {qtl_cm} cM", fontsize=13, y=0.98)
fig.tight_layout(rect=[0, 0, 1, 0.96])
out_pdf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_qtl_scan_py.pdf")
fig.savefig(out_pdf, dpi=150)
print(f"\nPlot saved to {out_pdf}")

# Cleanup
shutil.rmtree(workdir, ignore_errors=True)
