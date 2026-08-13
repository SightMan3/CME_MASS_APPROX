"""
LASCO C3 FITS preparation for Thomson-scattering CME mass estimates.

Pipeline:
    headers -> geometry -> pylon angle -> ONE static mask -> base difference
    -> masked brightness sum per frame -> mass(t) curve -> plateau

Key difference from the detection pipeline: the mask is built ONCE per event
and reused for every frame, so the integration region is fixed and the
mass(t) plateau is interpretable.

NOTE ON CALIBRATION: this module does geometry and masking only. The data you
feed it must already be level-1 (vignetting-corrected, flat-fielded,
exposure-normalised, in Mean Solar Brightness). See `check_calibrated()`.
"""

from dataclasses import dataclass
import warnings

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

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

