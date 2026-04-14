"""Output parsers for GeneHunter text output."""

from __future__ import annotations

import re


def _strip_prompts(lines: list[str]) -> list[str]:
    return [re.sub(r"^[a-z]+:\d+>\s*", "", line) for line in lines]


def parse_scan_output(lines: list[str], section: str = "total") -> list[dict]:
    """Parse scan results from GeneHunter output.

    Returns a list of dicts, each with arrays: position, lod_score,
    npl_score, p_value, information.  For section="pedigree", one dict
    per pedigree; for "total", a single-element list.
    """
    lines = _strip_prompts(lines)
    results = []

    if section == "total":
        total_idx = [i for i, l in enumerate(lines) if "Totalling pedigrees" in l]
        if not total_idx:
            return []
        header_idx = [
            i for i, l in enumerate(lines) if re.match(r"position\s+LOD", l, re.I)
        ]
        header_idx = [h for h in header_idx if h > total_idx[0]]
        if not header_idx:
            return []
        tbl = _extract_scan_table(lines, header_idx[0] + 1)
        if tbl:
            results.append(tbl)

    elif section == "pedigree":
        ped_idx = [i for i, l in enumerate(lines) if "analyzing pedigree" in l]
        for pi, pidx in enumerate(ped_idx):
            m = re.search(r"analyzing pedigree\s+(\S+)", lines[pidx])
            ped_name = m.group(1).rstrip(".") if m else f"ped{pi}"
            header_idx = [
                i for i, l in enumerate(lines)
                if re.match(r"position\s+(LOD|lod)", l, re.I)
            ]
            header_idx = [h for h in header_idx if h > pidx]
            if pi + 1 < len(ped_idx):
                header_idx = [h for h in header_idx if h < ped_idx[pi + 1]]
            if not header_idx:
                continue
            tbl = _extract_scan_table(lines, header_idx[0] + 1)
            if tbl:
                tbl["pedigree"] = ped_name
                results.append(tbl)

    return results


def _extract_scan_table(lines: list[str], start: int) -> dict | None:
    positions, lod, npl, pval, info = [], [], [], [], []
    i = start
    while i < len(lines):
        line = lines[i].strip()
        if not line or re.match(
            r"^(analyzing|Totalling|OBSERVED|npl:|\.\.\.|interval|goodbye)", line
        ):
            break
        fields = line.split()
        if len(fields) >= 5:
            positions.append(fields[0])
            lod.append(float(fields[1]))
            npl.append(float(fields[2]))
            pval.append(float(fields[3]))
            info.append(float(fields[4]))
        else:
            break
        i += 1

    if not positions:
        return None

    result = {
        "lod_score": lod,
        "npl_score": npl,
        "p_value": pval,
        "information": info,
    }
    # Determine if numeric positions or marker names
    try:
        result["position"] = [float(p) for p in positions]
    except ValueError:
        result["marker"] = positions
        result["position"] = list(range(1, len(positions) + 1))

    return result


def parse_tdt_output(lines: list[str]) -> dict:
    """Parse TDT results. Returns dict with marker, allele, transmitted, etc."""
    tdt_start = [i for i, l in enumerate(lines) if "TDT Summary" in l]
    if not tdt_start:
        return {"marker": [], "allele": [], "transmitted": [], "untransmitted": [],
                "chi2": [], "p_value": []}

    markers, alleles, transmitted, untransmitted, chi2, pvals = [], [], [], [], [], []
    current_marker = None

    for i in range(tdt_start[0], len(lines)):
        line = lines[i]
        m = re.match(r"^Marker\s+(\S+)", line)
        if m:
            current_marker = m.group(1)
            continue
        if current_marker and re.match(r"^\s+\d+", line):
            fields = line.split()
            if len(fields) >= 5:
                markers.append(current_marker)
                alleles.append(int(fields[0]))
                transmitted.append(float(fields[1]))
                untransmitted.append(float(fields[2]))
                chi2.append(float(fields[3]))
                pvals.append(float(fields[4]))

    return {
        "marker": markers,
        "allele": alleles,
        "transmitted": transmitted,
        "untransmitted": untransmitted,
        "chi2": chi2,
        "p_value": pvals,
    }


def parse_recombination_output(lines: list[str]) -> dict:
    """Parse OBSERVED RECOMBINATION section."""
    rec_start = [i for i, l in enumerate(lines) if "OBSERVED RECOMBINATION" in l]
    if not rec_start:
        return {"interval": [], "theta": [], "observed": []}

    intervals, thetas, observed = [], [], []
    for i in range(rec_start[0] + 2, len(lines)):
        line = lines[i].strip()
        if not line or re.match(r"^(analyzing|npl:|goodbye)", line):
            break
        fields = line.split()
        if len(fields) >= 3:
            intervals.append(fields[0])
            thetas.append(float(fields[1]))
            observed.append(float(fields[2]))

    return {"interval": intervals, "theta": thetas, "observed": observed}


def parse_he_output(lines: list[str]) -> dict:
    """Parse Haseman-Elston output."""
    header_idx = [i for i, l in enumerate(lines) if re.search(r"position\s+beta\s+LOD", l, re.I)]
    if not header_idx:
        return {"position": [], "beta": [], "lod": []}

    positions, betas, lods = [], [], []
    for i in range(header_idx[0] + 1, len(lines)):
        line = lines[i].strip()
        if not line or re.match(r"^(npl:|goodbye)", line):
            break
        fields = line.split()
        if len(fields) >= 3:
            positions.append(float(fields[0]))
            betas.append(float(fields[1]))
            lods.append(float(fields[2]))

    return {"position": positions, "beta": betas, "lod": lods}


def parse_vc_output(lines: list[str]) -> dict:
    """Parse variance-components output."""
    header_idx = [i for i, l in enumerate(lines) if re.search(r"position\s+LOD", l, re.I)]
    if not header_idx:
        return {"position": [], "lod": []}

    positions, lods = [], []
    sigma = {"sigma2_0": [], "sigma2_1": [], "sigma2_2": []}

    for i in range(header_idx[-1] + 1, len(lines)):
        line = lines[i].strip()
        if not line or re.match(r"^(npl:|goodbye)", line):
            break
        fields = line.split()
        if len(fields) >= 2:
            positions.append(float(fields[0]))
            lods.append(float(fields[1]))
            if len(fields) >= 3:
                sigma["sigma2_0"].append(float(fields[2]))
            if len(fields) >= 4:
                sigma["sigma2_1"].append(float(fields[3]))
            if len(fields) >= 5:
                sigma["sigma2_2"].append(float(fields[4]))

    result = {"position": positions, "lod": lods}
    for k, v in sigma.items():
        if v:
            result[k] = v
    return result


def parse_estimate_output(lines: list[str]) -> dict:
    """Parse estimate command output (IBD sharing)."""
    header_idx = [i for i, l in enumerate(lines) if re.search(r"position\s+z0\s+z1\s+z2", l, re.I)]
    if not header_idx:
        return {"position": [], "z0": [], "z1": [], "z2": []}

    positions, z0, z1, z2 = [], [], [], []
    for i in range(header_idx[0] + 1, len(lines)):
        line = lines[i].strip()
        if not line or re.match(r"^(npl:|goodbye)", line):
            break
        fields = line.split()
        if len(fields) >= 4:
            positions.append(float(fields[0]))
            z0.append(float(fields[1]))
            z1.append(float(fields[2]))
            z2.append(float(fields[3]))

    return {"position": positions, "z0": z0, "z1": z1, "z2": z2}
