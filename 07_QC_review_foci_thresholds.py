# ============================================================
# 07_QC_review_foci_thresholds.py
# ------------------------------------------------------------
# Purpose : Per-nucleus interactive review of ilastik foci segmentation.
#           ONE global classifier is applied to every nucleus (probability
#           maps are assumed already exported from ilastik). For each
#           nucleus this shows the raw 53BP1 stack with a LIVE overlay of
#           the thresholded foci, lets you accept the default probability
#           threshold or set a new one, and stores the chosen value per
#           nucleus to a CSV. Progress is written after every nucleus, so
#           the review is resumable and re-runnable.
#
# Input   : - Registered raw 53BP1 crops, nested as
#             <BASE>/<genotype>/crops/registered/<class>/*.tif
#           - Matching ilastik probability maps in
#             <BASE>/<genotype>/crops/probability/ (flat, both classes)
#
# Output  : <BASE>/foci_thresholds.csv
#             columns: nucleus_id, cell_class, threshold_prob, status
#
# Next step : 08_track_foci.py reads the CSV and applies each nucleus'
#             threshold to its probability map before TrackMate tracking.
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

import os
from ij import IJ, ImagePlus, ImageStack
from ij.gui import DialogListener, NonBlockingGenericDialog, Overlay
from ij.io import DirectoryChooser
from ij.plugin.filter import ThresholdToSelection
from ij.process import ImageProcessor
from java.awt import Color, Rectangle

# ── PATH CONFIG ───────────────────────────────────────────────
# BASE is resolved in this order:
#   1) the PIPELINE_BASE environment variable, if set
#   2) an interactive folder-chooser dialog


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

# Registered raw 53BP1 crops and probability maps nest under a
# genotype subfolder before class:
#   BASE/WT/crops/registered/G1
#   BASE/WT/crops/probability          (flat per genotype, both classes)
#   BASE/KO/crops/registered/S_G2
#   BASE/KO/crops/probability
RAW_DIRS = {}
PROB_DIRS = {}
for geno in GENOTYPES:
    for cls in CELL_CLASSES:
        RAW_DIRS[(geno, cls)] = os.path.join(
            BASE, geno, "crops", "registered", cls)
        PROB_DIRS[(geno, cls)] = os.path.join(
            BASE, geno, "crops", "probability")

RAW_SUFFIX = ".tif"
PROB_SUFFIX = "_Probabilities.tiff"
OUT_CSV = os.path.join(BASE, "foci_thresholds.csv")

RAW_FOCI_CH = 1     # 53BP1 channel in the raw crop          (1-based)
FOCI_PROB_CH = 1     # foci CLASS index in the prob map        (1-based)
N_CLASSES = 3     # total classes exported by ilastik
# ilastik interleaves: frame layout is
# t0c0, t0c1, t0c2, t1c0, t1c1, t1c2, ...
# so foci frames = every N_CLASSES-th starting at
# index (FOCI_PROB_CH - 1)  [0-based]

GLOBAL_DEFAULT_PROB = 0.40   # starting threshold (probability, 0-1)

OVERLAY_COLOR = Color.cyan
STROKE_WIDTH = 0.5
ZOOM = 4.0
SHOW_PROB_WINDOW = True       # also open the probability stack side by side

TEST_MODE = False              # True -> only first TEST_N nuclei
TEST_N = 2
# ────────────────────────────────────────────────────────────


def get_raw_processors(imp, ch):
    """Return one ImageProcessor per timepoint for channel `ch` of a
    standard hyperstack (registered raw crop)."""
    nC = imp.getNChannels()
    nZ = imp.getNSlices()
    nT = imp.getNFrames()
    stack = imp.getStack()
    procs = []
    if nC <= 1 and nT <= 1:
        for i in range(1, imp.getStackSize() + 1):
            procs.append(stack.getProcessor(i))
        return procs
    tcount = nT if nT > 1 else nZ
    for t in range(1, tcount + 1):
        idx = imp.getStackIndex(
            ch, 1, t) if nT > 1 else imp.getStackIndex(
            ch, t, 1)
        procs.append(stack.getProcessor(idx))
    return procs


def get_prob_processors(imp, foci_class_idx, n_classes):
    """Return one ImageProcessor per timepoint for the foci class from an
    ilastik probability map exported as multipage TIFF.
    ilastik interleaves classes: frame order is
        t0c0, t0c1, t0c2, t1c0, t1c1, t1c2, ...
    so foci frames are at 0-based indices:
        foci_class_idx, foci_class_idx + n_classes,
        foci_class_idx + 2*n_classes, ...
    foci_class_idx is 0-based (FOCI_PROB_CH - 1)."""
    stack = imp.getStack()
    total = imp.getStackSize()
    offset = foci_class_idx          # 0-based class offset
    procs = []
    i = offset + 1                   # ImageStack is 1-based
    while i <= total:
        procs.append(stack.getProcessor(i))
        i += n_classes
    return procs


def build_stack_imp(procs, title):
    w = procs[0].getWidth()
    h = procs[0].getHeight()
    st = ImageStack(w, h)
    for i, ip in enumerate(procs):
        st.addSlice("t" + str(i + 1), ip)
    return ImagePlus(title, st)


def apply_zoom(imp, zoom):
    try:
        ic = imp.getCanvas()
        w = imp.getWidth()
        h = imp.getHeight()
        ic.setMagnification(zoom)
        ic.setSourceRect(Rectangle(0, 0, w, h))
        ic.setDrawingSize(int(w * zoom), int(h * zoom))
        imp.getWindow().pack()
    except BaseException:
        pass


def find_pairs():
    pairs = []
    for geno, cell_class in sorted(RAW_DIRS.keys()):
        rdir = RAW_DIRS[(geno, cell_class)]
        pdir = PROB_DIRS.get((geno, cell_class), "")
        if not os.path.isdir(rdir):
            IJ.log("  (missing raw dir) " + rdir)
            continue
        names = sorted([f for f in os.listdir(rdir)
                        if f.lower().endswith(RAW_SUFFIX.lower())])
        for name in names:
            base = os.path.splitext(name)[0]
            raw_path = os.path.join(rdir, name)
            prob_path = os.path.join(pdir, base + PROB_SUFFIX)
            if os.path.isfile(prob_path):
                pairs.append((base, cell_class, raw_path, prob_path))
            else:
                IJ.log("  (no probability map) " + base +
                       "   expected: " + prob_path)
    IJ.log("Found " + str(len(pairs)) + " raw/probability pairs.")
    return pairs


def load_existing_csv():
    d = {}
    if not os.path.isfile(OUT_CSV):
        return d
    f = open(OUT_CSV, "r")
    try:
        lines = f.read().splitlines()
    finally:
        f.close()
    for line in lines[1:]:
        if not line.strip():
            continue
        parts = line.split(",")
        if len(parts) >= 3:
            nid = parts[0]
            cls = parts[1]
            try:
                thr = float(parts[2])
            except BaseException:
                thr = GLOBAL_DEFAULT_PROB
            status = parts[3] if len(parts) >= 4 else ""
            d[nid] = (cls, thr, status)
    return d


def write_csv(records):
    f = open(OUT_CSV, "w")
    try:
        f.write("nucleus_id,cell_class,threshold_prob,status\n")
        for nid in sorted(records.keys()):
            cls, thr, status = records[nid]
            f.write(nid + "," + cls + "," + ("%.4f" %
                    thr) + "," + status + "\n")
    finally:
        f.close()


def review_nucleus(nuc_id, cell_class, raw_path, prob_path, default_frac):
    """Returns (chosen_fraction, status_string, stop_flag)."""
    raw_imp = IJ.openImage(raw_path)
    prob_imp = IJ.openImage(prob_path)
    if raw_imp is None or prob_imp is None:
        IJ.log("  ! could not open images - keeping default")
        return (default_frac, "default(open-failed)", False)

    raw_procs = get_raw_processors(raw_imp, RAW_FOCI_CH)
    prob_procs = get_prob_processors(prob_imp, FOCI_PROB_CH - 1, N_CLASSES)
    nT = min(len(raw_procs), len(prob_procs))
    if len(raw_procs) != len(prob_procs):
        IJ.log("  ! frame count mismatch (raw=" + str(len(raw_procs)) +
               ", prob=" + str(len(prob_procs)) + ") - using " + str(nT))

    bd = prob_imp.getBitDepth()
    scale = 1.0 if bd == 32 else (255.0 if bd == 8 else 65535.0)

    raw_disp = build_stack_imp(raw_procs[:nT],
                               nuc_id + "  [" + cell_class + "]  raw 53BP1")
    raw_disp.show()
    raw_disp.resetDisplayRange()
    IJ.run(raw_disp, "Enhance Contrast", "saturated=0.35")   # see dim nuclei
    apply_zoom(raw_disp, ZOOM)
    try:
        raw_disp.getWindow().setLocation(60, 80)
    except BaseException:
        pass

    prob_disp = None
    if SHOW_PROB_WINDOW:
        prob_disp = build_stack_imp(
            prob_procs[:nT], nuc_id + "  foci probability")
        prob_disp.show()
        prob_disp.resetDisplayRange()
        apply_zoom(prob_disp, ZOOM)
        try:
            x2 = 60 + int(raw_disp.getWidth() * ZOOM) + 90
            prob_disp.getWindow().setLocation(x2, 80)
        except BaseException:
            pass

    gd = NonBlockingGenericDialog("Foci threshold - " + nuc_id)
    gd.addMessage("Class: " + cell_class + "      frames: " + str(nT) +
                  "\nDefault: " + ("%.2f" % default_frac) +
                  "      (prob map bit depth: " + str(bd) + ")" +
                  "\nScroll frames to check across time; toggle "
                  "overlay to see raw.")
    default_pct = int(round(default_frac * 100))
    gd.addSlider("Foci probability threshold (%)", 0, 100, default_pct)
    gd.addCheckbox("Show segmentation overlay", True)
    gd.enableYesNoCancel("Save & Next", "Skip (keep default)")

    sliders = gd.getSliders()
    slider = sliders.get(sliders.size() - 1)
    cbs = gd.getCheckboxes()
    cb = cbs.get(cbs.size() - 1)

    def redraw():
        show = cb.getState()
        if not show:
            raw_disp.setOverlay(None)
            raw_disp.updateAndDraw()
            return
        thr_value = (slider.getValue() / 100.0) * scale
        ov = Overlay()
        for t in range(1, nT + 1):
            ip = prob_procs[t - 1]
            ip.setThreshold(thr_value, scale, ImageProcessor.NO_LUT_UPDATE)
            roi = ThresholdToSelection().convert(ip)
            ip.resetThreshold()
            if roi is not None:
                roi.setPosition(t)
                roi.setStrokeColor(OVERLAY_COLOR)
                roi.setStrokeWidth(STROKE_WIDTH)
                ov.add(roi)
        raw_disp.setOverlay(ov)
        raw_disp.updateAndDraw()

    class _L(DialogListener):
        def dialogItemChanged(self, gd2, e):
            redraw()
            return True

    gd.addDialogListener(_L())
    redraw()              # initial overlay at the default threshold
    gd.showDialog()

    stop = False
    if gd.wasCanceled():
        chosen = default_frac
        status = "default(stopped)"
        stop = True
    elif gd.wasOKed():
        chosen = slider.getValue() / 100.0
        status = "custom" if abs(
            chosen - default_frac) > 1e-9 else "default(confirmed)"
    else:                 # "Skip (keep default)"
        chosen = default_frac
        status = "default(skipped)"

    raw_disp.changes = False
    raw_disp.close()
    if prob_disp is not None:
        prob_disp.changes = False
        prob_disp.close()

    return (chosen, status, stop)


def main():
    IJ.log("\n=== Foci threshold review ===")
    pairs = find_pairs()
    if not pairs:
        IJ.log("No (raw, probability) pairs found. Check the path constants.")
        return

    # one-time layout diagnostic on the first probability map
    pimp = IJ.openImage(pairs[0][3])
    if pimp is not None:
        total_frames = pimp.getStackSize()
        expected_foci_frames = total_frames / N_CLASSES
        IJ.log("First prob map [" + pairs[0][0] + "]:  total frames=" +
               str(total_frames) + "  N_CLASSES=" + str(N_CLASSES) +
               "  -> foci frames=" + str(expected_foci_frames) +
               "  bitDepth=" + str(pimp.getBitDepth()) +
               "  (foci class=" + str(FOCI_PROB_CH) + ", 0-based offset=" +
               str(FOCI_PROB_CH - 1) + ")")
        pimp.close()

    if TEST_MODE:
        pairs = pairs[:TEST_N]
        IJ.log("TEST_MODE on: reviewing " +
               str(len(pairs)) + " nucleus/nuclei.")

    existing = load_existing_csv()
    records = dict(existing)

    n = len(pairs)
    for i, (nuc_id, cell_class, raw_path, prob_path) in enumerate(pairs):
        IJ.log("[" + str(i + 1) + "/" + str(n) + "] " +
               nuc_id + " (" + cell_class + ")")
        # resume: start from previously saved value if present
        if nuc_id in existing:
            default_frac = existing[nuc_id][1]
        else:
            default_frac = GLOBAL_DEFAULT_PROB
        chosen, status, stop = review_nucleus(
            nuc_id, cell_class, raw_path, prob_path, default_frac)
        records[nuc_id] = (cell_class, chosen, status)
        write_csv(records)   # persist after EVERY nucleus
        IJ.log("    -> threshold = " + ("%.2f" %
               chosen) + "   (" + status + ")")
        if stop:
            IJ.log("Review stopped by user. Progress saved.")
            break

    IJ.log("Done. CSV: " + OUT_CSV)


main()
