import sys
from datetime import datetime, timedelta
from pathlib import Path

from astropy.io import fits
import numpy as np
 
from sunpy.net import Fido, attrs as a
from CME_MASS_APPROX_PACKAGE.compute_mass import event_mass, plot_curve, clean
import shutil
 
def fetch(start, end, out_dir, clean=True):
    out_dir = Path(out_dir)
    if clean and out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = Fido.search(a.Time(start, end), a.Instrument("LASCO"), a.Detector("C3"))
    
    for block in res:
        block.remove_rows([i for i, f in enumerate(block["fileid"])
                           if f"level_05/" not in str(f)])


    Fido.fetch(res, path=str(out_dir / "{file}"), progress=True)
    return sorted(out_dir.glob("*.fts"))
 

def usable(paths, want="L05"):
    out = []
    for p in paths:
        try:
            d = fits.getdata(p).astype(float)
        except Exception:
            continue
        if d.shape != (1024, 1024) or not np.isfinite(d).any():
            continue

        if (d == 0).sum() > 0.001 * d.size:      # >~1000 zero pixels
            continue
        med = np.nanmedian(d)
        is_l05 = med > 1.0          # raw DN ~1e3; MSB ~1e-11
        if (want == "L05") == is_l05:
            out.append(p)

    exps = np.array([fits.getheader(p).get('EXPTIME', np.nan) for p in out])
    med = np.nanmedian(exps)
    keep = np.abs(exps - med) < 0.05 * med      # within 5% of the median
    return [p for p, k in zip(out, keep) if k]

def run(onset, root, cdaw_central_pa, cdaw_width, hours_after=12, pre_hours=2):
    onset = datetime.fromisoformat(onset)
    d = Path(root) / onset.strftime("event_%Y%m%d_%H%M")

    mass_dir = d / "mass"
    if mass_dir.exists():
        shutil.rmtree(mass_dir)
 
    pre = fetch(onset - timedelta(hours=pre_hours),
                onset - timedelta(minutes=12), d / "pre_event")
    frames = fetch(onset, onset + timedelta(hours=hours_after), d / "frames")

    pre    = usable(pre)
    frames = usable(frames)
    print(f"{len(pre)} pre, {len(frames)} frames after filtering")
 
    if not pre or not frames:
        raise RuntimeError(f"missing data: {len(pre)} pre, {len(frames)} frames")


    result = event_mass(pre[-1], frames, d / "mass", cdaw_central_pa=cdaw_central_pa, cdaw_width=cdaw_width)

    return result


# result = run('2017-07-23T04:48:00', "./event01")


# plot_curve(result, save_to="mass_curve.png")
# print(f"\nmass = {result['plateau_mass_g']:.3e} g "f"(plateau reached: {result['plateau_reached']})")
# print(f"{result['smooth_plateau_max']:.3e} g (smoothed)")


# d = fits.getdata("event01/event_20150621_0235/pre_event/35424519.fts")
# print(d.dtype, d.shape, np.nanmin(d), np.nanmax(d), np.unique(d)[:5])