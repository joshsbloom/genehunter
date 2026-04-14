"""Sib-pair analyses: IBD estimation, exclusion mapping, IBD dump."""

from __future__ import annotations

import tempfile
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

from ._engine import gh_run
from ._parsers import parse_estimate_output
from ._types import GeneticMap
from .scan import _resolve_files


@dataclass
class EstimateResult:
    results: dict
    raw_output: list[str]

    def __repr__(self) -> str:
        n = len(self.results.get("position", []))
        return f"Sib-pair IBD estimation ({n} positions)"


@dataclass
class ExcludeResult:
    results: dict
    raw_output: list[str]

    def __repr__(self) -> str:
        return "Exclusion mapping result (see raw_output)"


@dataclass
class IbdResult:
    raw_output: list[str]
    ibd: dict  # position, pair, prior_z0..z2, z0..z2

    def __repr__(self) -> str:
        n = len(self.ibd.get("position", []))
        return f"IBD dump result ({n} entries)"


def _parse_ibd_dist(path: str) -> dict:
    """Parse ibd_dist.out file."""
    lines = Path(path).read_text().splitlines()
    if len(lines) < 2:
        return {}
    positions, pairs = [], []
    pz0, pz1, pz2, z0, z1, z2 = [], [], [], [], [], []
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) >= 8:
            try:
                positions.append(float(fields[0].strip()))
                pairs.append(fields[1].strip())
                pz0.append(float(fields[2].strip()))
                pz1.append(float(fields[3].strip()))
                pz2.append(float(fields[4].strip()))
                z0.append(float(fields[5].strip()))
                z1.append(float(fields[6].strip()))
                z2.append(float(fields[7].strip()))
            except (ValueError, IndexError):
                continue
    return {
        "position": positions, "pair": pairs,
        "prior_z0": pz0, "prior_z1": pz1, "prior_z2": pz2,
        "z0": z0, "z1": z1, "z2": z2,
    }


def gh_estimate(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    pairs_used: str = "all",
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> EstimateResult:
    """Estimate IBD sharing for affected sib pairs."""
    workdir = tempfile.mkdtemp(prefix="gh_est_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        outfile = str(Path(workdir) / "estimate_out.txt")
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        if pairs_used != "all":
            cmds.append(f"pairs used {pairs_used}")
        cmds.append(f"estimate {pf} {outfile}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return EstimateResult(results=parse_estimate_output(out), raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_exclude(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    relative_risk: float = 2,
    pairs_used: str = "all",
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> ExcludeResult:
    """Exclusion mapping using affected sib-pair data."""
    workdir = tempfile.mkdtemp(prefix="gh_excl_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        outfile = str(Path(workdir) / "exclude_out.txt")
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        if pairs_used != "all":
            cmds.append(f"pairs used {pairs_used}")
        cmds.append(f"exclude {pf} {outfile}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return ExcludeResult(results={}, raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_dump_ibd(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> IbdResult:
    """Dump IBD sharing probabilities."""
    workdir = tempfile.mkdtemp(prefix="gh_ibd_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        cmds.append("compute sharing on")
        cmds.append("dump ibd on")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)

        # Parse ibd_dist.out
        ibd_file = Path(workdir) / "ibd_dist.out"
        ibd_data = _parse_ibd_dist(str(ibd_file)) if ibd_file.exists() else {}

        return IbdResult(raw_output=out, ibd=ibd_data)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
