from SSW_bridge import calibrate
from SSW_bridge import show_routine
from astropy.io import fits
import numpy as np

written, log = calibrate(["./event01/frames/32305541.fts"], "./test_L1")


d = fits.getdata("./test_L1/32305541_L1.fts")
r = fits.getdata("./event01/frames/32305541.fts").astype(float)
print("L1  median/max:", np.nanmedian(d), np.nanmax(d))
print("L05 median/max:", np.median(r), r.max())
print("ratio:", np.nanmedian(d)/np.median(r))

show_routine("c3_massimg", save_to="massimg_doc.txt")