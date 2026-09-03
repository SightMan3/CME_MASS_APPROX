"""
Call SolarSoft (via GDL or IDL) from Python for LASCO C3 Level-1 calibration
and CME mass, using compiled procedures rather than batch scripts.

WHY PROCEDURES: `gdl script.pro` executes each line independently at $MAIN$,
so multi-line FOR blocks never form ("Variable is undefined: I", "CONTINUE
must be enclosed within a FOR..."). Defining `pro name` in name.pro and
invoking it by name makes GDL compile the file as a unit first.

File lists are passed through a text file, not embedded in the source, because
IDL/GDL enforces a source line-length limit that a few dozen absolute paths
would exceed.
"""

from pathlib import Path
import os
import shutil
import subprocess
import tempfile

import numpy as np
from tqdm import tqdm
from astropy.io import fits


# ----------------------------------------------------------------------
# Interpreter and environment
# ----------------------------------------------------------------------

def find_interpreter(prefer="gdl"):
    order = ["gdl", "idl"] if prefer == "gdl" else ["idl", "gdl"]
    for name in order:
        path = shutil.which(name)
        if path:
            return name, path
    raise RuntimeError("Neither 'gdl' nor 'idl' found on PATH.")


def _path_env(work_dir, base_env=None):
    """
    Build an environment whose GDL_PATH/IDL_PATH includes our temp directory
    plus the GDL library and the SSW tree.
    """
    env = dict(base_env or os.environ)

    ssw = env.get("SSW", "/usr/local/ssw")
    gdl_lib = env.get("GDL_LIB", "/usr/share/gnudatalanguage/lib")

    # parts = [str(work_dir), f"+{gdl_lib}", f"+{ssw}"]
    parts = [str(work_dir),
         os.path.expanduser("~/projects/MASS_APPROX/CME_MASS_APPROX_PACKAGE/ssw_patch"),
         f"+{gdl_lib}", f"+{ssw}"]
    joined = ":".join(parts)

    env["GDL_PATH"] = joined
    env["IDL_PATH"] = joined
    return env

def _run_progress(proc_name, work_dir, total, env=None,
                  log_path="ssw.log", desc="Mass images"):
    """Run a compiled procedure, showing a progress bar; full log goes to file."""
    _, exe = find_interpreter()
    run_env = _path_env(work_dir, env)

    with open(log_path, "w") as log, \
        tqdm(total=total, unit="file", desc=desc) as bar:
        p = subprocess.Popen(
            [exe, "-quiet", "-e", proc_name],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1, env=run_env, cwd=str(work_dir),
        )
        for line in p.stdout:
            log.write(line)
            if line.startswith(("OK:", "FAILED:")):
                bar.update(1)
                if line.startswith("FAILED:"):
                    bar.write(line.rstrip())
        p.wait()
    return p.returncode




# ----------------------------------------------------------------------
# Introspection
# ----------------------------------------------------------------------

def show_routine(routine, env=None, timeout=120, save_to=None):
    """
    Print an SSW routine's doc header. Output is piped, not paged, so it will
    not trap you in `more`.
    """
    name, exe = find_interpreter()
    work = Path(tempfile.mkdtemp(prefix="sswdoc_"))
    try:
        run_env = _path_env(work, env)
        proc = subprocess.run(
            [exe, "-quiet", "-e", f"doc_library, '{routine}'"],
            capture_output=True, text=True, timeout=timeout,
            env=run_env, cwd=str(work),
        )
    finally:
        shutil.rmtree(work, ignore_errors=True)

    text = proc.stdout or proc.stderr
    if save_to:
        Path(save_to).write_text(text)
        print(f"Wrote {save_to}")
    else:
        print(text)
    return text


def smoke_test(env=None):
    """Check GDL can resolve the routines we depend on."""
    work = Path(tempfile.mkdtemp(prefix="sswsmoke_"))
    try:
        name, exe = find_interpreter()
        run_env = _path_env(work, env)
        checks = ["c3_calibrate", "readfits", "sxaddpar", "writefits",
                  "c3_massimg", "c3_calfactor"]
        cmd = " & ".join(
            f"print, '{r}: ' + file_which('{r}.pro')" for r in checks
        )
        proc = subprocess.run(
            [exe, "-quiet", "-e", cmd],
            capture_output=True, text=True, timeout=120,
            env=run_env, cwd=str(work),
        )
        print(proc.stdout or proc.stderr)
        return proc.stdout
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    smoke_test()