"""Multipoint and single-point linkage scans."""

from __future__ import annotations

import tempfile
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

from ._engine import gh_run
from ._formats import write_locus_file, write_pedigree_file
from ._parsers import parse_scan_output, parse_recombination_output
from ._types import GeneticMap


@dataclass
class ScanResult:
    """Result of a linkage scan."""

    total: dict
    per_pedigree: list[dict]
    recombination: Optional[dict]
    raw_output: list[str]
    analysis: str
    map_function: Optional[str]

    def __repr__(self) -> str:
        lines = ["GeneHunter linkage scan", f"  Analysis: {self.analysis}"]
        lines.append(f"  Pedigrees: {len(self.per_pedigree)}")
        if self.total and self.total.get("lod_score"):
            lods = self.total["lod_score"]
            lines.append(f"  Max LOD: {max(lods):.3f}")
            npls = self.total["npl_score"]
            lines.append(f"  Max NPL: {max(npls):.3f}")
        return "\n".join(lines)


def _resolve_files(locus_file, pedigree_file, workdir):
    """Write GeneticMap / dict to temp files if needed."""
    if isinstance(locus_file, GeneticMap):
        lf = str(write_locus_file(locus_file, Path(workdir) / "loci.dat"))
    else:
        lf = str(Path(locus_file).resolve())

    if isinstance(pedigree_file, dict):
        pf = str(write_pedigree_file(pedigree_file, Path(workdir) / "ped.pre"))
    else:
        pf = str(Path(pedigree_file).resolve())

    return lf, pf


def gh_scan(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    analysis: str = "both",
    map_function: str = "kosambi",
    increment: int = 5,
    off_end: float = 0,
    max_bits: int = 16,
    haplotype: bool = False,
    count_recs: bool = False,
    heterogeneity: bool = False,
    score: str = "all",
    discard: bool = False,
    gh_path: Optional[str] = None,
) -> ScanResult:
    """Run a multipoint linkage scan."""
    workdir = tempfile.mkdtemp(prefix="gh_scan_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if analysis != "both":
            cmds.append(f"analysis {analysis.upper()}")
        if map_function == "haldane":
            cmds.append("map function haldane")
        cmds.append(f"increment steps {increment}")
        if off_end > 0:
            cmds.append(f"off end {off_end:.2f}")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        if score == "pairs":
            cmds.append("score pairs")
        if haplotype:
            cmds.append("haplotype on")
        if count_recs:
            cmds.append("count recs on")
        if discard:
            cmds.append("discard on")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat het" if heterogeneity else "total stat")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)

        total_list = parse_scan_output(out, section="total")
        per_ped = parse_scan_output(out, section="pedigree")
        rec = parse_recombination_output(out) if count_recs else None

        return ScanResult(
            total=total_list[0] if total_list else {},
            per_pedigree=per_ped,
            recombination=rec,
            raw_output=out,
            analysis=analysis,
            map_function=map_function,
        )
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_single_point(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    analysis: str = "both",
    max_bits: int = 16,
    score: str = "all",
    heterogeneity: bool = False,
    gh_path: Optional[str] = None,
) -> ScanResult:
    """Run a single-point (marker-by-marker) linkage analysis."""
    workdir = tempfile.mkdtemp(prefix="gh_sp_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}", "single point on"]
        if analysis != "both":
            cmds.append(f"analysis {analysis.upper()}")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        if score == "pairs":
            cmds.append("score pairs")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat het" if heterogeneity else "total stat")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)

        total_list = parse_scan_output(out, section="total")
        per_ped = parse_scan_output(out, section="pedigree")

        return ScanResult(
            total=total_list[0] if total_list else {},
            per_pedigree=per_ped,
            recombination=None,
            raw_output=out,
            analysis=analysis,
            map_function=None,
        )
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_haplotypes(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    method: str = "viterbi",
    map_function: str = "kosambi",
    gh_path: Optional[str] = None,
) -> dict:
    """Haplotype reconstruction.

    Runs a multipoint scan with haplotype output enabled and returns
    the reconstructed haplotypes from the haplo.dump file.

    Parameters
    ----------
    method : "viterbi" (default) or "maxprob"
    """
    workdir = tempfile.mkdtemp(prefix="gh_haplo_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        cmds.append("haplotype on")
        if method == "maxprob":
            cmds.append("haplotype method maxprob")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)

        haplo_file = Path(workdir) / "haplo.dump"
        raw_haplo = haplo_file.read_text().splitlines() if haplo_file.exists() else []

        return {"raw_haplotypes": raw_haplo, "raw_output": out}
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_simulate_null(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    n_sims: int = 1000,
    chrom_length: float = 150.0,
    gh_path: Optional[str] = None,
) -> dict:
    """Simulate null distribution for NPL scores.

    Runs GeneHunter's simulation routine to estimate the null distribution
    of the maximum NPL score across the genome.

    Returns dict with 'thresholds' (NPL values at p-value cutoffs) and 'raw_output'.
    """
    import re as _re

    workdir = tempfile.mkdtemp(prefix="gh_sim_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [
            f"load markers {lf}",
            f"scan pedigrees {pf}",
            "total stat",
            f"simulate {pf}",
            str(n_sims),
            str(chrom_length),
        ]
        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)

        thresholds = {}
        for line in out:
            m = _re.match(r"\s*([.0-9]+):\s+([0-9.eE+-]+)", line)
            if m:
                thresholds[m.group(1)] = float(m.group(2))
            m2 = _re.search(r"Maximum NPL seen:\s+([0-9.eE+-]+)", line)
            if m2:
                thresholds["max"] = float(m2.group(1))

        return {"thresholds": thresholds, "raw_output": out}
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
