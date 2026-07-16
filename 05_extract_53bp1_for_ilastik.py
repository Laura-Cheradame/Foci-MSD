# ============================================================
# 05_extract_53bp1_for_ilastik.py
# ------------------------------------------------------------
# Purpose : Extract the 53BP1 channel from registered 2-channel crops
#           and save as single-channel 16-bit TIFFs for ilastik batch
#           processing. Does NOT alter pixel values - pure channel split.
#
# Input   : <BASE>/<genotype>/crops/registered/<class>/*.tif
#
# Output  : <BASE>/<genotype>/crops/ilastik_input/<class>/*.tif
#
# Next step : Run 06_run_ilastik_batch.bat on these single-channel
#             files to export probability maps to
#             <BASE>/<genotype>/crops/probability/
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

import os
from ij import IJ, ImagePlus
from ij.io import DirectoryChooser
from ij.plugin import Duplicator

# ── PATH CONFIG ───────────────────────────────────────────────
# BASE is resolved in this order:
#   1) the PIPELINE_BASE environment variable, if set
#   2) an interactive folder-chooser dialog
# This keeps the script free of machine-specific hardcoded paths.


def get_base_dir():
    base = os.environ.get("PIPELINE_BASE")
    if not base:
        dc = DirectoryChooser(
            "Select the pipeline base folder (Automated Analysis Results)")
        base = dc.getDirectory()
        if base is None:
            raise RuntimeError("No base folder selected - aborting.")
    return base.rstrip("\\/")


BASE = get_base_dir()

# ── PARAMETERS ────────────────────────────────────────────────
GENOTYPES = ["WT", "KO"]
CELL_CLASSES = ["G1", "S_G2"]

# RAW_DIRS / OUT_DIRS are keyed by (genotype, cell_class), since crops
# nest into a genotype subfolder before class:
#   BASE/WT/crops/registered/G1
#   BASE/KO/crops/registered/S_G2   etc.
RAW_DIRS = {}
OUT_DIRS = {}
for geno in GENOTYPES:
    for cls in CELL_CLASSES:
        RAW_DIRS[(geno, cls)] = os.path.join(
            BASE, geno, "crops", "registered", cls)
        OUT_DIRS[(geno, cls)] = os.path.join(
            BASE, geno, "crops", "ilastik_input", cls)

CH_53BP1 = 1     # 53BP1 channel in the registered crop (1-based)

TEST_MODE = False
TEST_N = 2
# ────────────────────────────────────────────────────────────


def main():
    IJ.log("\n=== Extract 53BP1 channel for ilastik ===")

    for geno, cls in sorted(RAW_DIRS.keys()):
        rdir = RAW_DIRS[(geno, cls)]
        odir = OUT_DIRS[(geno, cls)]
        label = geno + "/" + cls
        if not os.path.isdir(rdir):
            IJ.log("Missing input dir: " + rdir)
            continue
        if not os.path.isdir(odir):
            os.makedirs(odir)

        names = sorted([f for f in os.listdir(rdir)
                        if f.lower().endswith(".tif")])
        if TEST_MODE:
            names = names[:TEST_N]
            IJ.log("TEST_MODE: processing " + str(len(names)) +
                   " file(s) from " + label)

        for name in names:
            in_path = os.path.join(rdir, name)
            out_path = os.path.join(odir, name)   # keep same filename

            imp = IJ.openImage(in_path)
            if imp is None:
                IJ.log("  ! could not open: " + name)
                continue

            nC = imp.getNChannels()
            nZ = imp.getNSlices()
            nT = imp.getNFrames()

            IJ.log("  " + name + "  C=" + str(nC) + " Z=" + str(nZ) +
                   " T=" + str(nT) + " bits=" + str(imp.getBitDepth()))

            if nC < CH_53BP1:
                IJ.log("    ! only " + str(nC) + " channel(s) - skipping")
                imp.close()
                continue

            if nC == 1:
                # already single-channel - just resave
                ch_imp = imp
            else:
                # Duplicator: (imp, firstC, lastC, firstZ, lastZ,
                #              firstT, lastT)
                tcount = nT if nT > 1 else nZ
                ch_imp = Duplicator().run(imp, CH_53BP1, CH_53BP1,
                                          1, 1, 1, tcount)

            # verify output is single-channel and 16-bit
            IJ.log("    -> C=" + str(ch_imp.getNChannels()) +
                   " T=" + str(ch_imp.getNFrames()) +
                   " Z=" + str(ch_imp.getNSlices()) +
                   " bits=" + str(ch_imp.getBitDepth()) +
                   " min=" + str(int(ch_imp.getProcessor().getMin())) +
                   " max=" + str(int(ch_imp.getProcessor().getMax())))

            IJ.saveAsTiff(ch_imp, out_path)
            ch_imp.close()
            imp.close()

    IJ.log("Done. Single-channel crops in genotype subfolders under: " + BASE)


main()
