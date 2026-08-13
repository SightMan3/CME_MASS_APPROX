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
         os.path.expanduser("~/projects/MASS_APPROX/ssw_patch"),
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
# Calibration
# ----------------------------------------------------------------------

_CALIBRATE_SRC = """
pro ssw_calibrate_batch

    listfile = 'inputs.txt'
    outdir   = 'OUTDIR_PLACEHOLDER'

    nlines = file_lines(listfile)
    files  = strarr(nlines)
    openr, lun, listfile, /get_lun
    readf, lun, files
    free_lun, lun

    for i = 0L, nlines - 1L do begin
        f = strtrim(files[i], 2)
        if strlen(f) eq 0 then continue

        catch, err
        if err ne 0 then begin
            catch, /cancel
            print, 'FAILED: ' + f + ' -- ' + !error_state.msg
            continue
        endif

        img = readfits(f, hdr, /silent)
        cal = c3_calibrate(img, hdr)

        base = file_basename(f)
        dot  = strpos(base, '.', /reverse_search)
        if dot gt 0 then base = strmid(base, 0, dot)
        outfile = outdir + '/' + base + '_L1.fts'

        sxaddpar, hdr, 'BUNIT', 'MSB', 'Mean Solar Brightness'
        sxaddhist, ' c3_calibrate.pro applied via python wrapper', hdr

        writefits, outfile, cal, hdr
        print, 'OK: ' + outfile
        catch, /cancel
    endfor

end
"""


def calibrate(input_files, outdir, env=None, timeout=1800, verbose=True,
              keep_workdir=False):
    """
    Run c3_calibrate on Level-0.5 FITS files. Writes *_L1.fts into outdir.

    Pass `env` from ssw_env.ssw_environment() if your shell doesn't already
    have the SSW variables exported.

    Returns (written_paths, stdout).
    """
    input_files = [Path(p).resolve() for p in input_files]
    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    work = Path(tempfile.mkdtemp(prefix="sswbridge_"))
    try:
        (work / "inputs.txt").write_text(
            "\n".join(str(p) for p in input_files) + "\n"
        )
        src = _CALIBRATE_SRC.replace("OUTDIR_PLACEHOLDER", str(outdir))
        (work / "ssw_calibrate_batch.pro").write_text(src)

        proc = _run("ssw_calibrate_batch", work, env=env,
                    timeout=timeout, verbose=verbose)
    finally:
        if not keep_workdir:
            shutil.rmtree(work, ignore_errors=True)

    written = sorted(outdir.glob("*_L1.fts"))
    return written, proc.stdout


# ----------------------------------------------------------------------
# CME mass via SSW's own routine
# ----------------------------------------------------------------------

_MASS_SRC = """
pro ssw_mass_batch

    infile  = 'INFILE_PLACEHOLDER'
    prefile = 'PREFILE_PLACEHOLDER'
    outfile = 'OUTFILE_PLACEHOLDER'

    catch, err
    if err ne 0 then begin
        catch, /cancel
        print, 'FAILED: ' + !error_state.msg
        return
    endif

    img = readfits(infile,  hdr,  /silent)
    pre = readfits(prefile, phdr, /silent)

    diff = img - pre
    mass = c3_massimg(diff, hdr)

    sxaddpar, hdr, 'BUNIT', 'g', 'Mass per pixel'
    writefits, outfile, mass, hdr
    print, 'OK: ' + outfile
    catch, /cancel

end
"""


def mass_image(level1_file, pre_event_file, outfile, env=None,
               timeout=600, verbose=True):
    """
    Run SSW's C3_MASSIMG on a base-differenced Level-1 frame. Output is grams
    per pixel; mask and nansum to get total mass.

    Verify the signature first with show_routine('c3_massimg') -- it has
    changed across SSW releases.
    """
    work = Path(tempfile.mkdtemp(prefix="sswmass_"))
    try:
        src = (_MASS_SRC
               .replace("INFILE_PLACEHOLDER", str(Path(level1_file).resolve()))
               .replace("PREFILE_PLACEHOLDER", str(Path(pre_event_file).resolve()))
               .replace("OUTFILE_PLACEHOLDER", str(Path(outfile).resolve())))
        (work / "ssw_mass_batch.pro").write_text(src)

        _run("ssw_mass_batch", work, env=env, timeout=timeout, verbose=verbose)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    out = Path(outfile)
    return out if out.exists() else None


def total_mass(mass_file, mask=None):
    """Sum a C3_MASSIMG output to a single mass in grams."""
    with fits.open(mass_file) as hdul:
        data = np.asarray(hdul[0].data, dtype=np.float64)
    if mask is not None:
        data = np.where(mask, np.nan, data)
    return float(np.nansum(np.where(data > 0, data, 0.0)))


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