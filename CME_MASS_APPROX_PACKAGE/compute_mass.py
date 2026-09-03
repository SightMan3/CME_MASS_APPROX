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

from CME_MASS_APPROX_PACKAGE.SSW_bridge import _run_progress

import subprocess
from tqdm import tqdm
from scipy.signal import savgol_filter
from dataclasses import dataclass

from scipy.ndimage import median_filter

#----------------------------------------------------------------------
# C3 prep
#----------------------------------------------------------------------
R_SUN_KM = 6.957e5


# ----------------------------------------------------------------------
# 1. Header -> geometry
# ----------------------------------------------------------------------

@dataclass
class C3Geometry:
    """Per-event geometry, derived once from a reference header."""
    shape: tuple
    center_x: float          # 0-based pixel
    center_y: float          # 0-based pixel
    arcsec_per_pixel: float
    rsun_arcsec: float
    r_arcsec: np.ndarray     # radius of every pixel, arcsec
    theta: np.ndarray        # position angle, [0, 2pi)
    r_rsun: np.ndarray       # radius in solar radii

    @property
    def km_per_pixel(self):
        """Plate scale at the plane of sky (1 AU distance)."""
        return self.arcsec_per_pixel * 725.27  # km per arcsec at 1 AU


def build_geometry(header):
    """
    Derive pixel geometry from a LASCO FITS header.

    Uses CRPIX/CDELT/RSUN rather than assuming a 1024x1024 frame centred at
    (512, 512) -- C3 ships both full-res and 2x2-binned, and the true Sun
    centre is offset from the frame centre.
    """
    naxis1 = int(header["NAXIS1"])
    naxis2 = int(header["NAXIS2"])

    # FITS CRPIX is 1-based; numpy is 0-based.
    center_x = float(header.get("CRPIX1", naxis1 / 2 + 0.5)) - 1.0
    center_y = float(header.get("CRPIX2", naxis2 / 2 + 0.5)) - 1.0

    arcsec_per_pixel = abs(float(header.get("CDELT1", 56.0)))

    # RSUN in LASCO headers is the solar radius in arcsec.
    rsun_arcsec = float(header.get("RSUN", 960.0))

    y_idx, x_idx = np.indices((naxis2, naxis1))
    x_arcsec = (x_idx - center_x) * arcsec_per_pixel
    # y increases downward in array order -> flip so theta is sky-standard.
    y_arcsec = (center_y - y_idx) * arcsec_per_pixel

    r_arcsec = np.hypot(x_arcsec, y_arcsec)
    theta = np.mod(np.arctan2(y_arcsec, x_arcsec), 2 * np.pi)

    return C3Geometry(
        shape=(naxis2, naxis1),
        center_x=center_x,
        center_y=center_y,
        arcsec_per_pixel=arcsec_per_pixel,
        rsun_arcsec=rsun_arcsec,
        r_arcsec=r_arcsec,
        theta=theta,
        r_rsun=r_arcsec / rsun_arcsec,
    )



def despike(image, size=3):
    """
    Remove cosmic-ray hits (sharp single-pixel spikes). Replaces only pixels
    that deviate hard from their local median, so real CME structure survives.
    """
    finite = np.nan_to_num(image, nan=0.0)
    med = median_filter(finite, size=size)
    resid = finite - med
    scale = np.nanstd(resid)
    spikes = np.abs(resid) > 5 * scale
    out = image.copy()
    out[spikes] = med[spikes]
    return out




def find_plateau(sums, tol=0.20):
    """
    Locate the saturation plateau: the maximum stable value before the curve
    declines (material leaving the FOV).

    Returns (value, index, reached_plateau). `reached_plateau` is False when
    the curve never flattens -- flag those events, as fast/wide CMEs can exit
    C3 before saturating, and a non-flattening curve can also mean the data
    is not linearly calibrated.
    """
    sums = np.asarray(sums, dtype=float)
    if sums.size < 3:
        return np.nan, -1, False

    peak_idx = int(np.nanargmax(sums))
    peak_val = sums[peak_idx]

    # Plateau if neighbours sit within tol of the peak.
    lo = max(0, peak_idx - 1)
    hi = min(sums.size - 1, peak_idx + 1)
    neighbours = sums[lo:hi + 1]
    flat = np.all(np.abs(neighbours - peak_val) < tol * abs(peak_val))

    return peak_val, peak_idx, bool(flat)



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

def build_event_mask(reference_mass_file, central_pa, width, r_min_rsun=3.7, r_max_rsun=30.0):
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

    # mask everything except the halo if halo is not HALO.
    # Using Central PA to get center angle and width of the CME, then masking everything outside that range.

    outside_wedge = np.zeros(geom.theta.shape, dtype=bool)

    if (central_pa is not None and np.isfinite(central_pa)
            and width is not None and np.isfinite(width) and width < 360):

        # geom.theta: CCW from +x (solar west). CDAW PA: CCW from solar
        # north toward east.  PA = theta - 90 deg.
        theta_pa = np.mod(np.rad2deg(geom.theta) - 90.0, 360.0)

        # wrap-safe angular separation, then cut outside the padded wedge
        sep = np.abs(np.mod(theta_pa - central_pa + 180.0, 360.0) - 180.0)
        outside_wedge = sep > (width / 2.0 + 15.0)  # 15 deg padding to catch halo edges

    return (occulter | outer | corners | outside_wedge), geom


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

    out = m.copy()
    out[bad] = med[bad]          # or np.nan to leave gaps
    return out, bad

def event_mass(pre_event_file, frame_files, outdir, cdaw_central_pa, cdaw_width, env=None,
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

    mask, geom = build_event_mask(mass_files[0], cdaw_central_pa, cdaw_width, r_min_rsun, r_max_rsun)
    times, masses = mass_curve(mass_files, mask=mask)
    plateau, idx, flat = find_plateau(masses)

    masses_c, _ = clean(masses)

    w = min(21, len(masses_c) if len(masses_c) % 2 else len(masses_c) - 1)
    smooth = savgol_filter(masses_c, window_length=max(w, 5), polyorder=3) if len(masses_c) >= 5 else masses_c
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
        "masses_clean": masses_c,
        "smooth_plateau_max": smooth_plateau,
        "plateau_mass_g": plateau,
        "plateau_index": idx,
        "plateau_reached": smooth_flat,
    }


def plot_curve(result, save_to=None):
    """Quick look at mass(t). The plateau should be visibly flat."""
    import matplotlib.pyplot as plt

    masses = result["masses_clean"]
    smooth = savgol_filter(masses, window_length=21, polyorder=3)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(range(len(masses)), masses, "o-", lw=1.5, ms=4)
    ax.plot(range(len(result["masses"])), result["masses"], "o-", lw=1.5, ms=4, color="orange")
    ax.plot(range(len(smooth)), smooth, "-", lw=2, color="red")
    ax.axhline(result["plateau_mass_g"], ls="--", lw=1, color="grey")
    ax.axvline(result["plateau_index"], ls=":", lw=1, color="grey")
    ax.set_xlabel("frame index")
    ax.set_ylabel("CME mass (g)")
    ax.set_title(
        f"plateau = {result['smooth_plateau_max']:.2e} g"
        f"{'' if result['plateau_reached'] else '  (NOT reached)'}"
    )
    fig.tight_layout()

    if save_to:
        fig.savefig(save_to, dpi=130)
        print(f"Wrote {save_to}")
    return fig


# if __name__ == "__main__":
#     import sys

#     if len(sys.argv) < 4:
#         print("Usage: python mass_pipeline.py <pre_event.fts> <frames_dir> <outdir>")
#         sys.exit(1)

#     pre = sys.argv[1]
#     frames = sorted(Path(sys.argv[2]).glob("*.fts"))
#     result = event_mass(pre, frames, sys.argv[3])
#     plot_curve(result, save_to="mass_curve.png")