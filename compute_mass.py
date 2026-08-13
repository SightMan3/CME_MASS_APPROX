"""
CME mass(t) curve for one event, using SSW's C3_MASSIMG.

C3_MASSIMG(Bn, Fn) takes FILENAMES of Level-0.5 files -- it calls
c3_calibrate on both internally, reconciles their area and summing,
differences them, and calls CALC_CME_MASS. So there is no separate
calibration step and no manual base difference here: feed it raw L0.5.

The output is a mass image in grams per pixel. This module masks it and sums
to a single mass per frame, giving the mass(t) curve whose plateau is the
CME's total mass.

Pipeline:
    pre-event L0.5 + frame L0.5  ->  c3_massimg  ->  grams/pixel image
    -> mask -> nansum -> mass(t) -> plateau
"""

from pathlib import Path
import shutil
import tempfile

import numpy as np
from astropy.io import fits

from SSW_bridge import _run_progress
from c3_prep import build_geometry, find_plateau, despike

import subprocess
from tqdm import tqdm
from scipy.signal import savgol_filter


from scipy.ndimage import median_filter

# ----------------------------------------------------------------------
# IDL side
# ----------------------------------------------------------------------

_MASSCURVE_SRC = """
pro ssw_masscurve_batch

    basefile = 'BASE_PLACEHOLDER'
    listfile = 'LIST_PLACEHOLDER'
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

        ; C3_MASSIMG calibrates both frames and differences them itself.
        mass = c3_massimg(basefile, f)

        ; Carry the frame's own header so timing and geometry survive.
        dummy = readfits(f, hdr, /silent)

        base = file_basename(f)
        dot  = strpos(base, '.', /reverse_search)
        if dot gt 0 then base = strmid(base, 0, dot)
        outfile = outdir + '/' + base + '_mass.fts'

        sxaddpar, hdr, 'BUNIT', 'g', 'Mass per pixel (grams)'
        sxaddhist, ' c3_massimg.pro via python mass pipeline', hdr

        writefits, outfile, mass, hdr
        print, 'OK: ' + outfile
        catch, /cancel
    endfor

end
"""



def run_mass_images(pre_event_file, frame_files, outdir, env=None,
                    timeout=7200, verbose=True):
    """
    Run c3_massimg for every frame against a single fixed pre-event base.

    Both inputs must be Level-0.5 .fts -- do NOT pass pre-calibrated files,
    since c3_massimg calibrates internally and would double-apply it.

    Returns the list of written mass images.
    """
    pre_event_file = Path(pre_event_file).resolve()
    frame_files = [Path(p).resolve() for p in frame_files]
    outdir = Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    work = Path(tempfile.mkdtemp(prefix="sswmass_"))
    try:
        list_path = work / "inputs.txt"
        list_path.write_text("\n".join(str(p) for p in frame_files) + "\n")

        src = (_MASSCURVE_SRC
               .replace("BASE_PLACEHOLDER", str(pre_event_file))
               .replace("LIST_PLACEHOLDER", str(list_path))
               .replace("OUTDIR_PLACEHOLDER", str(outdir)))
        (work / "ssw_masscurve_batch.pro").write_text(src)

        _run_progress("ssw_masscurve_batch", work, total=len(frame_files),
              env=env, log_path=str(outdir / "ssw.log"))
    finally:
        shutil.rmtree(work, ignore_errors=True)

    return sorted(outdir.glob("*_mass.fts"))


# ----------------------------------------------------------------------
# Python side: mask, sum, curve
# ----------------------------------------------------------------------

def build_event_mask(reference_mass_file, r_min_rsun=3.7, r_max_rsun=30.0):
    """
    One fixed mask for the whole event, from the first mass image's header.

    No pylon search is needed: c3_calibrate has already applied the
    instrument mask (c3_cl_mask_lvl1.fts), so the pylon and occulter are
    already blanked. This adds a geometric guard against edge artefacts and
    the rectangular frame's corners.
    """
    with fits.open(reference_mass_file) as hdul:
        header = hdul[0].header

    geom = build_geometry(header)

    occulter = geom.r_rsun < r_min_rsun
    outer = geom.r_rsun > r_max_rsun
    half_min = min(geom.shape) / 2.0
    corners = geom.r_arcsec > (half_min * geom.arcsec_per_pixel)

    return (occulter | outer | corners), geom


def frame_mass(mass_file, mask=None, do_despike=True, clip_negative=True):
    """
    Total mass in grams for one frame.

    Negative pixels (noise, imperfect base subtraction) are clipped to zero by
    default. Set clip_negative=False to let them cancel -- useful as a
    diagnostic, since a large negative total signals a bad base frame.
    """
    with fits.open(mass_file) as hdul:
        data = np.asarray(hdul[0].data, dtype=np.float64)
        header = hdul[0].header

    if do_despike:
        data = despike(data)
    if mask is not None:
        data = np.where(mask, np.nan, data)
    if clip_negative:
        data = np.where(data > 0, data, 0.0)

    total = float(np.nansum(data))
    time = f"{header.get('DATE-OBS', '')} {header.get('TIME-OBS', '')}".strip()
    return total, time


def mass_curve(mass_files, mask=None, **kwargs):
    """Build (times, masses_in_grams) across the event."""
    times, masses = [], []
    for path in mass_files:
        total, time = frame_mass(path, mask=mask, **kwargs, clip_negative=False)
        masses.append(total)
        times.append(time)
    return times, np.asarray(masses)


# ----------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------

def clean(masses, k=5, thresh=3):
    m = np.asarray(masses, float)
    med = median_filter(m, size=k, mode="nearest")
    resid = m - med
    mad = np.median(np.abs(resid - np.median(resid)))
    bad = np.abs(resid) > thresh * 1.4826 * mad

    ###
    # DEBUG
    ###
    bad_idx = np.where(bad)[0]
    for i in bad_idx:
        h = fits.getheader(frames[i])
        print(frames[i].name, h.get('EXPTIME'), h.get('NAXIS1'), h.get('LEBXSUM'))
    ###
    # DEBUG
    ###

    out = m.copy()
    out[bad] = med[bad]          # or np.nan to leave gaps
    return out, bad

def event_mass(pre_event_file, frame_files, outdir, env=None,
               r_min_rsun=3.7, r_max_rsun=30.0, verbose=True):
    """
    End-to-end mass for one CME event.

    Returns a dict with the full curve plus the plateau value -- the plateau,
    not the final frame, is the CME's total mass. Mass is conserved, so the
    curve rises as material clears the occulter, flattens once the CME is
    fully inside the field of view, then falls as it exits past 30 R_sun.

    `plateau_reached` False means the curve never flattened: the CME may have
    left C3 before saturating, so extend the frame window and re-run.
    """
    mass_files = run_mass_images(pre_event_file, frame_files, outdir,
                                 env=env, verbose=False)
    if not mass_files:
        raise RuntimeError("c3_massimg produced no output -- check the log.")

    mask, geom = build_event_mask(mass_files[0], r_min_rsun, r_max_rsun)
    times, masses = mass_curve(mass_files, mask=mask)
    plateau, idx, flat = find_plateau(masses)

    smooth = savgol_filter(masses, window_length=21, polyorder=3)
    smooth_plateau, smooth_idx, smooth_flat = find_plateau(smooth)

    if verbose:
        print(f"\n{len(mass_files)} frames")
        # for t, m in zip(times, masses):
        #     print(f"  {t}   {m:.3e} g")
        print(f"\nPlateau: {plateau:.3e} g at frame {idx} ({times[idx]})")
        print(f"Plateau reached: {flat}")
        if not flat:
            print("  -> curve did not flatten; widen the frame window.")

    return {
        "mass_files": mass_files,
        "geometry": geom,
        "mask": mask,
        "times": times,
        "masses": masses,
        "smooth_plateau_max": smooth_plateau,
        "plateau_mass_g": plateau,
        "plateau_index": idx,
        "plateau_reached": flat,
    }


def plot_curve(result, save_to=None):
    """Quick look at mass(t). The plateau should be visibly flat."""
    import matplotlib.pyplot as plt

    masses = result["masses"]
    clean_masses, bad_masses = clean(masses)
    smooth = savgol_filter(clean_masses, window_length=21, polyorder=3)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(range(len(masses)), masses, "o-", lw=1.5, ms=4)
    ax.plot(range(len(clean_masses)), clean_masses, "o-", lw=1.5, ms=4, color="orange")
    ax.plot(range(len(smooth)), smooth, "-", lw=2, color="red")
    ax.axhline(result["plateau_mass_g"], ls="--", lw=1, color="grey")
    ax.axvline(result["plateau_index"], ls=":", lw=1, color="grey")
    ax.set_xlabel("frame index")
    ax.set_ylabel("CME mass (g)")
    ax.set_title(
        f"plateau = {result['plateau_mass_g']:.2e} g"
        f"{'' if result['plateau_reached'] else '  (NOT reached)'}"
    )
    fig.tight_layout()

    if save_to:
        fig.savefig(save_to, dpi=130)
        print(f"Wrote {save_to}")
    return fig


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 4:
        print("Usage: python mass_pipeline.py <pre_event.fts> <frames_dir> <outdir>")
        sys.exit(1)

    pre = sys.argv[1]
    frames = sorted(Path(sys.argv[2]).glob("*.fts"))
    result = event_mass(pre, frames, sys.argv[3])
    plot_curve(result, save_to="mass_curve.png")