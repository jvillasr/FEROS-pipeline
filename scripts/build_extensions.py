"""Build CERES extensions while keeping build work outside the source tree."""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import sys
import sysconfig
import tempfile


REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]


def build_root() -> pathlib.Path:
    """Use an explicit build root, configured temporary storage or the user cache."""
    configured = os.environ.get("FEROS_BUILD_ROOT") or os.environ.get("TMPDIR")
    cache = pathlib.Path(os.environ.get("XDG_CACHE_HOME", str(pathlib.Path.home() / ".cache")))
    return pathlib.Path(configured).expanduser().resolve() if configured else cache / "feros-pipeline" / "build"


def run_command(command: list[str], cwd: pathlib.Path, scratch: pathlib.Path) -> None:
    env = os.environ.copy()
    env["TMPDIR"] = str(scratch)
    env.setdefault("CC", "gcc")
    env.setdefault("FC", "gfortran")
    env["FFLAGS"] = f"{env.get('FFLAGS', '')} -ffixed-line-length-none".strip()
    cache = pathlib.Path(env.get("XDG_CACHE_HOME", str(pathlib.Path.home() / ".cache")))
    env.setdefault("MPLCONFIGDIR", str(cache / "feros-pipeline" / "matplotlib"))
    print(f"+ {' '.join(command)}  # cwd={cwd}", flush=True)
    subprocess.run(command, cwd=str(cwd), env=env, check=True)


def main() -> int:
    destination = build_root()
    destination.mkdir(parents=True, exist_ok=True)
    scratch = pathlib.Path(tempfile.mkdtemp(prefix="feros-build-", dir=str(destination)))
    print(f"Build work directory: {scratch}", flush=True)
    marsh_source = REPO_ROOT / "utils" / "OptExtract"
    ccf_source = REPO_ROOT / "utils" / "CCF"
    marsh_build = scratch / "marsh"
    ccf_build = scratch / "ccf"
    ccf_build.mkdir()
    suffix = sysconfig.get_config_var("EXT_SUFFIX")
    try:
        run_command(
            [sys.executable, "setup.py", "build_ext",
             "--build-temp", str(marsh_build / "temp"),
             "--build-lib", str(marsh_build / "lib")],
            marsh_source,
            scratch,
        )
        for name in ("CCF.pyf", "CCF.f"):
            shutil.copyfile(ccf_source / name, ccf_build / name)
        run_command(
            [sys.executable, "-m", "numpy.f2py", "-c", "--backend", "meson",
             "--build-dir", str(ccf_build / "build"),
             "CCF.pyf", "CCF.f"],
            ccf_build,
            scratch,
        )
        shutil.copy2(marsh_build / "lib" / f"Marsh{suffix}", marsh_source)
        shutil.copy2(ccf_build / f"CCF{suffix}", ccf_source)
    finally:
        print(f"Build work retained for inspection: {scratch}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
