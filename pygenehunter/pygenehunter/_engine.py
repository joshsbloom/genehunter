"""GeneHunter binary discovery and execution."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Optional, Union


def gh_find(gh_path: Optional[Union[str, Path]] = None) -> Path:
    """Find the GeneHunter executable.

    Search order: explicit path > PYGENEHUNTER_GH_PATH env var >
    system PATH (as gh_genehunter) > common install locations.
    """
    # 1. Explicit path
    if gh_path is not None:
        p = Path(gh_path)
        if p.exists():
            return p.resolve()

    # 2. Environment variable
    env_path = os.environ.get("PYGENEHUNTER_GH_PATH")
    if env_path and Path(env_path).exists():
        return Path(env_path).resolve()

    # 3. System PATH
    found = shutil.which("gh_genehunter")
    if found:
        return Path(found).resolve()

    # 4. Common locations
    candidates = [
        Path.home() / "genehunter" / "cgenehunter/GH-V2.1_r2" / "gh",
        Path.home() / "Documents" / "genehunter" / "cgenehunter/GH-V2.1_r2" / "gh",
        Path("/usr/local/bin/gh_genehunter"),
        Path("/opt/genehunter/gh"),
    ]
    for cand in candidates:
        if cand.exists():
            return cand.resolve()

    raise FileNotFoundError(
        "GeneHunter executable 'gh' not found. "
        "Set PYGENEHUNTER_GH_PATH or pass gh_path= explicitly."
    )


def gh_run(
    commands: list[str],
    workdir: Optional[Union[str, Path]] = None,
    gh_path: Optional[Union[str, Path]] = None,
) -> list[str]:
    """Run GeneHunter commands and return stdout lines.

    Writes commands to a temp file, pipes to the gh binary via stdin,
    captures stdout + stderr, and returns the output lines.
    """
    if gh_path is None:
        gh_path = gh_find()
    gh_path = Path(gh_path)
    if not gh_path.exists():
        raise FileNotFoundError(f"GeneHunter binary not found at: {gh_path}")

    commands = list(commands) + ["quit"]
    script = "\n".join(commands)

    if workdir is None:
        workdir = tempfile.mkdtemp(prefix="gh_run_")
        cleanup = True
    else:
        workdir = str(workdir)
        cleanup = False

    script_file = tempfile.NamedTemporaryFile(
        mode="w", suffix=".txt", dir=workdir, delete=False, prefix="gh_script_"
    )
    script_file.write(script)
    script_file.close()

    try:
        result = subprocess.run(
            [str(gh_path)],
            stdin=open(script_file.name),
            capture_output=True,
            text=True,
            cwd=workdir,
        )
        output = result.stdout + result.stderr
        return output.splitlines()
    finally:
        os.unlink(script_file.name)
        if cleanup:
            import shutil as _shutil
            _shutil.rmtree(workdir, ignore_errors=True)
