# ============================================================
# 04_register_crops.py
# ------------------------------------------------------------
# Purpose : Apply MultiStackReg Rigid Body registration to each
#           nucleus crop, computing the transform on the H2B
#           channel and applying it to both channels.
#
# Input   : crops/G1/  and  crops/S_G2/  subfolders
#           Each file is a 2-channel hyperstack:
#             ch1 = 53BP1, ch2 = H2B
#
# Output  : crops/registered/G1/  and  crops/registered/S_G2/
#           Same 2-channel hyperstack format, motion-corrected.
#
# Next step : 05_extract_53bp1_for_ilastik.py
# Run in    : Fiji Script Editor (language = Python / Jython)
# Requires  : MultiStackReg plugin in Fiji
# ============================================================

import os
import tempfile

from ij import IJ, WindowManager
from ij.io import OpenDialog
from ij.plugin import Duplicator, HyperStackConverter

# ── PARAMETERS ─────────────────────────────────────────────────
TEST_MODE = False   # set False to process all files
# ────────────────────────────────────────────────────────────

# ── PATH CONFIG ───────────────────────────────────────────────
# No hardcoded paths: select any file inside the crops folder
# interactively; the crops folder itself is derived from it.
od = OpenDialog("Select any file inside the crops folder", None)
cropsDir = os.path.dirname(od.getPath())
if os.path.basename(cropsDir) in ["G1", "S_G2"]:
    cropsDir = os.path.dirname(cropsDir)

print("Crops folder: " + cropsDir)

subfolders = ["G1", "S_G2"]
tmpDir = tempfile.mkdtemp()   # temp dir for transform files

for sub in subfolders:
    inDir = os.path.join(cropsDir, sub)
    outDir = os.path.join(cropsDir, "registered", sub)
    if not os.path.exists(inDir):
        print("Skipping " + sub + ": folder not found")
        continue
    if not os.path.exists(outDir):
        os.makedirs(outDir)

    files = sorted([f for f in os.listdir(inDir) if f.endswith(".tif")])
    if TEST_MODE:
        files = files[:1]
        print("\nTEST MODE --- processing 1 file in " + sub)
    else:
        print("\nProcessing " + sub + ": " + str(len(files)) + " files")

    for fname in files:
        fpath = os.path.join(inDir, fname)
        xfmPath = os.path.join(tmpDir, fname.replace(".tif", ".txt"))
        print("  Registering: " + fname)

        imp = IJ.openImage(fpath)
        nFrames = imp.getNFrames()

        # ------ EXTRACT CHANNELS -------------------------------------
        h2b = Duplicator().run(imp, 2, 2, 1, 1, 1, nFrames)
        h2b.setTitle("H2B_src")
        h2b.show()

        bp1 = Duplicator().run(imp, 1, 1, 1, 1, 1, nFrames)
        bp1.setTitle("BP1_src")
        bp1.show()

        # ------ REGISTER H2B AND SAVE TRANSFORM -----------------
        # Step 1: align H2B, save transform to file
        IJ.run(h2b, "MultiStackReg",
               "stack_1=H2B_src action_1=Align file_1=[" + xfmPath + "] " +
               "stack_2=None action_2=Ignore file_2=[] " +
               "transformation=[Rigid Body] save")

        # Step 2: load saved transform and apply to 53BP1
        IJ.run(
            bp1,
            "MultiStackReg",
            "stack_1=BP1_src action_1=[Load Transformation File] file_1=[" +
            xfmPath +
            "] " +
            "stack_2=None action_2=Ignore file_2=[] " +
            "transformation=[Rigid Body]")

        # ------ MERGE BACK INTO 2-CHANNEL HYPERSTACK -----------------
        bp1.setTitle("BP1_reg")
        h2b.setTitle("H2B_reg")
        IJ.run("Merge Channels...", "c1=[BP1_reg] c2=[H2B_reg] create")
        merged = IJ.getImage()
        merged = HyperStackConverter.toHyperStack(
            merged, 2, 1, nFrames, "xyzct", "Composite")

        # ------ SAVE -------------------------------------------------
        savePath = os.path.join(outDir, fname)
        IJ.saveAsTiff(merged, savePath)
        merged.close()
        imp.close()
        print("    Saved: " + savePath)

print("\nRegistration complete.")
print("Output: " + os.path.join(cropsDir, "registered"))

# Close all remaining open images
for imgID in WindowManager.getIDList() or []:
    img = WindowManager.getImage(imgID)
    if img is not None:
        img.close()
