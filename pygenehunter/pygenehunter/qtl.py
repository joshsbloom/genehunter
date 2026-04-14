"""QTL mapping: Haseman-Elston, variance components, non-parametric."""

from __future__ import annotations

import tempfile
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

from ._engine import gh_run
from ._parsers import parse_he_output, parse_vc_output
from ._types import GeneticMap
from .scan import _resolve_files


@dataclass
class HeResult:
    results: dict
    raw_output: list[str]

    def __repr__(self) -> str:
        n = len(self.results.get("position", []))
        return f"Haseman-Elston QTL ({n} positions)"


@dataclass
class VcResult:
    results: dict
    raw_output: list[str]
    dominance: bool

    def __repr__(self) -> str:
        n = len(self.results.get("position", []))
        return f"Variance-Components QTL ({n} positions, dominance={self.dominance})"


@dataclass
class NpQtlResult:
    raw_output: list[str]

    def __repr__(self) -> str:
        return "Non-parametric QTL result (see raw_output)"


def gh_haseman_elston(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> HeResult:
    """Haseman-Elston regression for QTL mapping."""
    workdir = tempfile.mkdtemp(prefix="gh_he_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        cmds.append(f"haseman elston {pf}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return HeResult(results=parse_he_output(out), raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_variance_components(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    dominance: bool = True,
    means_by_sex: bool = True,
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> VcResult:
    """Variance-components QTL analysis."""
    workdir = tempfile.mkdtemp(prefix="gh_vc_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        if not means_by_sex:
            cmds.append("means by sex off")
        vc_cmd = "variance components" if dominance else "no dom var"
        cmds.append(f"{vc_cmd} {pf}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return VcResult(results=parse_vc_output(out), raw_output=out, dominance=dominance)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_nonparametric_qtl(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> NpQtlResult:
    """Non-parametric QTL analysis."""
    workdir = tempfile.mkdtemp(prefix="gh_npqtl_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        cmds.append(f"nonparametric {pf}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return NpQtlResult(raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


@dataclass
class MlVarResult:
    """Result of ML variance or no-dominance-variance analysis."""
    results: dict  # position, lod, sigsq0, sigsq1, sigsq2
    raw_output: list[str]

    def __repr__(self) -> str:
        n = len(self.results.get("position", []))
        return f"ML Variance result ({n} positions)"


def _parse_ml_output(path: str) -> dict:
    """Parse ml.out or ml_ndv.out file."""
    from pathlib import Path as _Path
    p = _Path(path)
    if not p.exists():
        return {"position": [], "lod": [], "sigsq0": [], "sigsq1": [], "sigsq2": []}
    lines = p.read_text().splitlines()
    positions, lods, s0, s1, s2 = [], [], [], [], []
    for line in lines[1:]:  # skip header
        line = line.strip()
        if not line or line.startswith("*") or line.startswith("Phen") or line.startswith("Session"):
            break
        fields = line.split()
        if len(fields) >= 5:
            try:
                positions.append(float(fields[0]))
                lods.append(float(fields[1]))
                s0.append(float(fields[2]))
                s1.append(float(fields[3]))
                s2.append(float(fields[4]))
            except ValueError:
                break
    return {"position": positions, "lod": lods, "sigsq0": s0, "sigsq1": s1, "sigsq2": s2}


def gh_ml_variance(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> MlVarResult:
    """Maximum-likelihood variance estimation.

    Estimates independent variance components for each IBD sharing
    state (0, 1, 2 alleles shared) at each map position.
    """
    workdir = tempfile.mkdtemp(prefix="gh_mlv_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat")
        cmds.append("ml variance")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        results = _parse_ml_output(str(Path(workdir) / "ml.out"))
        return MlVarResult(results=results, raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_no_dom_var(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    map_function: str = "kosambi",
    increment: int = 5,
    max_bits: int = 16,
    gh_path: Optional[str] = None,
) -> MlVarResult:
    """No-dominance variance estimation.

    ML variance estimation under the constraint var(k) = a*(1 + k*z),
    i.e. variance is linear in IBD sharing.
    """
    workdir = tempfile.mkdtemp(prefix="gh_ndv_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if map_function == "haldane":
            cmds.append("map function haldane")
        if max_bits != 16:
            cmds.append(f"max bits {max_bits}")
        cmds.append(f"increment steps {increment}")
        cmds.append(f"scan pedigrees {pf}")
        cmds.append("total stat")
        cmds.append("no dom var")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        results = _parse_ml_output(str(Path(workdir) / "ml_ndv.out"))
        return MlVarResult(results=results, raw_output=out)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
