"""Transmission Disequilibrium Test (TDT) and p-excess tests."""

from __future__ import annotations

import re
import tempfile
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Union

from ._engine import gh_run
from ._parsers import parse_tdt_output
from ._types import GeneticMap
from .scan import _resolve_files


@dataclass
class TdtResult:
    """Result of a TDT analysis."""

    results: dict
    permutation_p: Optional[float]
    n_loci: int
    raw_output: list[str]

    def __repr__(self) -> str:
        lines = [f"GeneHunter TDT Analysis ({self.n_loci}-locus)"]
        n = len(self.results.get("marker", []))
        lines.append(f"  Allele-level results: {n}")
        if self.permutation_p is not None:
            lines.append(f"  Permutation p-value: {self.permutation_p:.4f}")
        return "\n".join(lines)


def gh_tdt(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    n_loci: int = 1,
    permutations: Optional[int] = None,
    skip_ambiguous: bool = False,
    one_parent: bool = False,
    quantitative: bool = False,
    gh_path: Optional[str] = None,
) -> TdtResult:
    """Run the Transmission Disequilibrium Test.

    Parameters
    ----------
    one_parent : if True, enable single-parent TDT (includes homozygous
        children from single-parent transmissions).
    quantitative : if True, enable quantitative TDT mode (counts all
        offspring, not just affected).
    """
    if n_loci < 1 or n_loci > 5:
        raise ValueError("n_loci must be between 1 and 5")

    workdir = tempfile.mkdtemp(prefix="gh_tdt_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}"]
        if skip_ambiguous:
            cmds.append("dhskip on")
        if one_parent:
            cmds.append("one parent tdt on")
        if quantitative:
            cmds.append("qtdt on")
        cmds.append(f"tdt {pf}")
        for k in range(2, n_loci + 1):
            cmds.append(f"tdt{k}")
        if permutations and permutations > 0:
            perm_cmd = "perm2" if n_loci >= 2 else "perm1"
            cmds.append(f"{perm_cmd} {permutations}")

        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        results = parse_tdt_output(out)

        perm_p = None
        perm_lines = [l for l in out if "simulations had higher max" in l]
        if perm_lines:
            m = re.search(r"(\d+) of (\d+)", perm_lines[0])
            if m:
                perm_p = int(m.group(1)) / int(m.group(2))

        return TdtResult(
            results=results,
            permutation_p=perm_p,
            n_loci=n_loci,
            raw_output=out,
        )
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def gh_pexcess(
    locus_file: Union[str, GeneticMap],
    pedigree_file: Union[str, dict],
    n_loci: int = 1,
    gh_path: Optional[str] = None,
) -> dict:
    """P-excess test for linkage disequilibrium.

    Computes the p-excess statistic for 1-, 2-, or 3-locus haplotypes.

    Parameters
    ----------
    n_loci : 1, 2, or 3
    """
    if n_loci < 1 or n_loci > 3:
        raise ValueError("n_loci must be 1, 2, or 3")

    workdir = tempfile.mkdtemp(prefix="gh_pex_")
    try:
        lf, pf = _resolve_files(locus_file, pedigree_file, workdir)
        cmds = [f"load markers {lf}", f"tdt {pf}", f"pexcess{n_loci}"]
        out = gh_run(cmds, workdir=workdir, gh_path=gh_path)
        return {"raw_output": out, "n_loci": n_loci}
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
