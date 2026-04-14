"""LINKAGE format I/O and map function conversions."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Union

import numpy as np

from ._types import DiseaseModel, GeneticMap, Marker


def cm_to_theta(
    cm: Union[float, np.ndarray],
    map_function: str = "kosambi",
) -> Union[float, np.ndarray]:
    """Convert centiMorgans to recombination fractions."""
    m = np.asarray(cm) / 100.0
    if map_function == "haldane":
        return 0.5 * (1.0 - np.exp(-2.0 * m))
    elif map_function == "kosambi":
        return 0.5 * np.tanh(2.0 * m)
    else:
        raise ValueError(f"Unknown map function: {map_function}")


def theta_to_cm(
    theta: Union[float, np.ndarray],
    map_function: str = "kosambi",
) -> Union[float, np.ndarray]:
    """Convert recombination fractions to centiMorgans."""
    theta = np.asarray(theta, dtype=float)
    if map_function == "haldane":
        return -50.0 * np.log(1.0 - 2.0 * theta)
    elif map_function == "kosambi":
        return 25.0 * np.log((1.0 + 2.0 * theta) / (1.0 - 2.0 * theta))
    else:
        raise ValueError(f"Unknown map function: {map_function}")


def write_locus_file(genetic_map: GeneticMap, path: Union[str, Path]) -> Path:
    """Write a LINKAGE-format locus file from a GeneticMap."""
    path = Path(path)
    dm = genetic_map.disease_model
    markers = genetic_map.markers
    n_loci = len(markers) + 1  # disease + markers

    lines = []
    lines.append(f"{n_loci} 0 0 5")
    lines.append("0 0.0 0.0 0")
    lines.append(" ".join(str(i) for i in range(1, n_loci + 1)))

    # Disease locus
    lines.append("1 2")
    lines.append(f"{1 - dm.disease_allele_freq:.6f} {dm.disease_allele_freq:.6f}")
    lines.append("1")
    lines.append(
        f"{dm.penetrances[0]:.6f} {dm.penetrances[1]:.6f} {dm.penetrances[2]:.6f}"
    )

    # Marker loci
    for m in markers:
        lines.append(f"3 {len(m.allele_freqs)} # {m.name}")
        lines.append(" ".join(f"{f:.4f}" for f in m.allele_freqs))

    # Recombination
    lines.append("0 0")
    thetas = cm_to_theta(np.array(genetic_map.distances), map_function="kosambi")
    all_thetas = np.concatenate([[0.5], thetas])
    lines.append(" ".join(f"{t:.6f}" for t in all_thetas))
    lines.append("1 0.1 0.45")

    path.write_text("\n".join(lines) + "\n")
    return path


def read_locus_file(path: Union[str, Path]) -> GeneticMap:
    """Read a LINKAGE-format locus file into a GeneticMap."""
    raw = Path(path).read_text().splitlines()
    # Strip inline comments and blank lines
    raw = [re.sub(r"<<.*$", "", line) for line in raw]
    raw = [line for line in raw if line.strip()]

    fields1 = raw[0].split()
    n_loci = int(fields1[0])

    # Line 2: mutation (skip), Line 3: map order (skip)
    pos = 3

    # Disease locus
    pos += 1  # skip header "1 2"
    dis_freqs = [float(x) for x in raw[pos].split() if _is_float(x)]
    pos += 1
    pos += 1  # skip n_liability_classes
    pen_vals = [float(x) for x in raw[pos].split() if _is_float(x)]
    pos += 1

    disease_model = DiseaseModel(dis_freqs[1], tuple(pen_vals[:3]))

    # Marker loci
    n_markers = n_loci - 1
    markers = []
    for i in range(n_markers):
        marker_line = raw[pos].strip()
        name_match = re.search(r"#\s*(.+)", marker_line)
        name = name_match.group(1).strip() if name_match else f"marker{i + 1}"
        parts = marker_line.split()
        n_alleles = int(parts[1])
        pos += 1
        freqs = [float(x) for x in raw[pos].split() if _is_float(x)]
        pos += 1
        markers.append(Marker(name, tuple(freqs[:n_alleles])))

    # Recombination section
    pos += 1  # skip "0 0" sex difference line
    theta_vals = [float(x) for x in raw[pos].split() if _is_float(x)]
    inter_thetas = np.array(theta_vals[1:])  # skip disease-to-marker1
    distances = tuple(float(x) for x in theta_to_cm(inter_thetas, map_function="kosambi"))

    return GeneticMap(tuple(markers), distances, disease_model)


def write_pedigree_file(
    ped: dict,
    path: Union[str, Path],
    phenotypes: list[str] | None = None,
) -> Path:
    """Write a LINKAGE-format pedigree file from a dict of arrays."""
    path = Path(path)
    n = len(ped["ped_id"])
    geno_keys = sorted(
        [k for k in ped if re.match(r"marker\d+_[12]$", k)],
        key=lambda k: (int(re.search(r"(\d+)", k).group(1)), k[-1]),
    )
    lines = []
    for i in range(n):
        parts = [
            str(ped["ped_id"][i]),
            str(ped["ind_id"][i]),
            str(ped["father_id"][i]),
            str(ped["mother_id"][i]),
            str(int(ped["sex"][i])),
            str(int(ped["affected"][i])),
        ]
        if geno_keys:
            geno_vals = [str(int(ped[k][i])) for k in geno_keys]
            parts.append(" ".join(geno_vals))
        if phenotypes:
            pheno_vals = []
            for pname in phenotypes:
                v = ped[pname][i]
                pheno_vals.append("-" if (v is None or np.isnan(v)) else str(v))
            parts.append(" ".join(pheno_vals))
        lines.append("\t".join(parts))
    path.write_text("\n".join(lines) + "\n")
    return path


def read_pedigree_file(path: Union[str, Path], n_markers: int) -> dict:
    """Read a LINKAGE-format pedigree file into a dict of arrays."""
    raw = Path(path).read_text().splitlines()
    raw = [line for line in raw if line.strip()]

    ped_ids, ind_ids, father_ids, mother_ids = [], [], [], []
    sexes, affecteds = [], []
    geno = {f"marker{m}_{'1' if a == 0 else '2'}": []
            for m in range(1, n_markers + 1) for a in range(2)}

    for line in raw:
        fields = line.split()
        ped_ids.append(fields[0])
        ind_ids.append(fields[1])
        father_ids.append(fields[2])
        mother_ids.append(fields[3])
        sexes.append(int(fields[4]))
        affecteds.append(int(fields[5]))
        for m in range(n_markers):
            idx1 = 6 + m * 2
            idx2 = idx1 + 1
            a1 = int(fields[idx1]) if idx1 < len(fields) else 0
            a2 = int(fields[idx2]) if idx2 < len(fields) else 0
            geno[f"marker{m + 1}_1"].append(a1)
            geno[f"marker{m + 1}_2"].append(a2)

    result = {
        "ped_id": np.array(ped_ids),
        "ind_id": np.array(ind_ids),
        "father_id": np.array(father_ids),
        "mother_id": np.array(mother_ids),
        "sex": np.array(sexes, dtype=int),
        "affected": np.array(affecteds, dtype=int),
    }
    for k, v in geno.items():
        result[k] = np.array(v, dtype=int)
    return result


def _is_float(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False
