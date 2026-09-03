"""Compute CME masses for a CDAW event list and quantify the error.

    python batch_validate.py test_CMEs.csv ./data results.csv

Resumable: already-processed events are skipped on re-run.
"""
import sys
import csv
import traceback
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

from CME_MASS_APPROX_PACKAGE.main import fetch, usable
from CME_MASS_APPROX_PACKAGE.compute_mass import event_mass

FIELDS = ["date", "time", "speed", "width", "cdaw_mass", "my_mass",
          "ratio", "log_ratio", "n_frames", "plateau_reached", 'flagged', "status"]


def process(onset, root, cdaw_central_pa, cdaw_width, hours_after=12, pre_hours=6):
    """Download, filter, compute. Returns (mass, n_frames, plateau_reached)."""
    d = Path(root) / onset.strftime("event_%Y%m%d_%H%M")

    mass_dir = d / "mass"
    if mass_dir.exists():
        import shutil
        shutil.rmtree(mass_dir)

    pre = usable(fetch(onset - timedelta(hours=pre_hours),
                       onset - timedelta(minutes=12), d / "pre_event"))
    frames = usable(fetch(onset, onset + timedelta(hours=hours_after),
                          d / "frames"))

    if not pre or not frames:
        raise RuntimeError(f"no data: {len(pre)} pre, {len(frames)} frames")

    r = event_mass(
        pre[-1], 
        frames, mass_dir, cdaw_central_pa=cdaw_central_pa, cdaw_width=cdaw_width, 
        verbose=False
        )
    mass = r.get("smooth_plateau_max", r["plateau_mass_g"])
    return mass, len(frames), r["plateau_reached"]


def run_batch(csv_in, root, csv_out):
    df = pd.read_csv(csv_in, index_col=0).dropna(subset=["Mass"])
    csv_out = Path(csv_out)

    done = set()
    if csv_out.exists():
        with open(csv_out, newline="") as fh:
            done = {(r["date"], r["time"]) for r in csv.DictReader(fh)}
        print(f"Resuming: {len(done)} already done")

    with open(csv_out, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        if not done:
            w.writeheader()

        for n, (_, ev) in enumerate(df.iterrows(), 1):
            if (ev.Date, ev.Time) in done:
                continue

            fixed_datetime = f"{ev.Date}T{ev.Time}".replace('/', '-')
            onset = datetime.fromisoformat(fixed_datetime)
            print(f"\n[{n}/{len(df)}] {onset}  CDAW={ev.Mass:.2e} g")

            row = {"date": ev.Date, "time": ev.Time, "speed": ev.Linear_Speed, "Central_PA": ev.Central_PA,
                   "width": ev.Width, "cdaw_mass": ev.Mass, "flagged": ev.get("mass_flagged", None)}
            try:
                mass, nf, flat = process(onset, root, cdaw_central_pa=ev.Central_PA, cdaw_width=ev.Width)
                row.update(my_mass=mass, n_frames=nf, plateau_reached=flat,
                           ratio=mass / ev.Mass,
                           log_ratio=np.log10(mass / ev.Mass) if mass > 0 else np.nan,
                           status="ok")
                print(f"  -> {mass:.2e} g   ratio {mass/ev.Mass:.2f}")
            except Exception as exc:
                traceback.print_exc()
                row.update(status=f"error: {str(exc)[:120]}")
                print(f"  -> FAILED")

            w.writerow(row)
            fh.flush()

    return csv_out


def stats(csv_out):
    """Error statistics for the paper."""
    df = pd.read_csv(csv_out)
    ok = df[(df.status == "ok") & df.ratio.notna() & (df.ratio > 0)]

    print(f"\n{'=' * 58}\nERROR STATISTICS  (n = {len(ok)} of {len(df)})\n{'=' * 58}")
    if len(ok) < 3:
        print("Too few successes.")
        return ok

    lr = ok.log_ratio.values
    ratio = ok.ratio.values

    # Log space is the right space: mass errors are multiplicative and
    # masses span orders of magnitude.
    print(f"\nRatio (mine / CDAW):")
    print(f"  median          {np.median(ratio):.3f}")
    print(f"  geometric mean  {10**np.mean(lr):.3f}   <- systematic bias")
    print(f"  16-84 pct       {np.percentile(ratio,16):.2f} - {np.percentile(ratio,84):.2f}")
    print(f"  min / max       {ratio.min():.2f} / {ratio.max():.2f}")

    print(f"\nLog10 ratio:")
    print(f"  mean            {np.mean(lr):+.3f}")
    print(f"  std             {np.std(lr, ddof=1):.3f}   <- scatter (dex)")
    print(f"  MAD             {np.median(np.abs(lr - np.median(lr))):.3f}")

    # Scatter after removing the systematic offset: the quantity to quote
    # if you correct for bias.
    resid = lr - np.mean(lr)
    print(f"\nAfter bias correction:")
    print(f"  1-sigma factor  {10**np.std(resid, ddof=1):.2f}x")
    print(f"  within 2x       {100*np.mean(np.abs(resid) < np.log10(2)):.0f}%")
    print(f"  within 3x       {100*np.mean(np.abs(resid) < np.log10(3)):.0f}%")

    print(f"\nMedian abs. relative error: "
          f"{100*np.median(np.abs(ratio - 1)):.0f}%")

    if "plateau_reached" in ok and ok.plateau_reached.notna().any():
        n_flat = (ok.plateau_reached == True).sum()
        print(f"\nPlateau reached: {n_flat}/{len(ok)}")

    # Does error depend on speed? Faster CMEs cross C3 sooner and may not
    # saturate within the frame window.
    if len(ok) > 10:
        c = np.corrcoef(ok.speed, np.abs(lr))[0, 1]
        print(f"Corr(speed, |log ratio|): {c:+.2f}")

    return ok


def plot(ok, save_to="mass_validation.png"):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))

    lim = [ok[["cdaw_mass", "my_mass"]].min().min() * 0.5,
           ok[["cdaw_mass", "my_mass"]].max().max() * 2]
    ax[0].loglog(lim, lim, "k--", lw=1, label="1:1")
    ax[0].fill_between(lim, [l/2 for l in lim], [l*2 for l in lim],
                       color="grey", alpha=0.15, label="factor 2")
    ax[0].scatter(ok.cdaw_mass, ok.my_mass, s=28, alpha=0.75)
    ax[0].set(xlabel="CDAW mass (g)", ylabel="This work (g)", xlim=lim, ylim=lim)
    ax[0].legend(fontsize=8)

    ax[1].hist(ok.log_ratio, bins=15, alpha=0.8)
    ax[1].axvline(0, color="k", ls="--", lw=1)
    ax[1].axvline(ok.log_ratio.mean(), color="r", lw=1.5,
                  label=f"mean {ok.log_ratio.mean():+.2f}")
    ax[1].set(xlabel="log10(mine / CDAW)", ylabel="count")
    ax[1].legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(save_to, dpi=130)
    print(f"\nWrote {save_to}")


if __name__ == "__main__":
    out = run_batch(sys.argv[1], sys.argv[2], sys.argv[3])
    ok = stats(out)
    if len(ok) >= 3:
        plot(ok)