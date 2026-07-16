# ============================================================
# 08_track_foci.py
# ------------------------------------------------------------
# Purpose : Detect and track 53BP1 foci per nucleus with TrackMate, using
#           the per-nucleus probability threshold chosen in the review
#           tool. Detection runs on the ilastik foci-probability channel;
#           intensity and area are measured on the UNTOUCHED raw 53BP1
#           channel (carried as a second channel so TrackMate measures it
#           natively). Tracking uses the LAP tracker with gap-closing so
#           foci that briefly drop below threshold do not fragment tracks.
#           Everything stays in PIXEL units; physical calibration is
#           applied later at the MSD step.
#
# Input   : - Registered raw 53BP1 crops, nested as
#             <BASE>/<genotype>/crops/registered/<class>/*.tif
#           - Matching ilastik probability maps in
#             <BASE>/<genotype>/crops/probability/ (flat, both classes)
#           - <BASE>/foci_thresholds.csv
#             (from 07_QC_review_foci_thresholds.py)
#
# Output  : <BASE>/foci_tracks.csv  (long format, one row per spot)
#             nucleus_id, cell_class, track_id, frame,
#             x_px, y_px, area_px2, mean_int_raw, total_int_raw, mean_prob
#           <BASE>/foci_edges.csv  (one row per edge / event)
#             nucleus_id, cell_class, source_track_id, target_track_id,
#             source_frame, target_frame, event_type
#             event_type: NORMAL | GAP | SPLIT | MERGE
#           <BASE>/foci_overlays/  (per-nucleus QC overlay TIFF)
#
# Next step : MSD / diffusion-coefficient extraction
#             (Ensemble_MSD_genotype_raw_vs_exclusion.m). Apply pixel
#             size (0.1816 um/px) and frame interval (300 s) THERE,
#             not here.
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

import os

from ij import IJ, ImagePlus, ImageStack
from ij.gui import Line, Overlay, OvalRoi
from ij.io import DirectoryChooser
from ij.measure import Calibration
from java.awt import Color

from fiji.plugin.trackmate import (
    Logger, Model, SelectionModel, Settings, TrackMate,
)
from fiji.plugin.trackmate.detection import ThresholdDetectorFactory

FeatureFilter = None
try:
    from fiji.plugin.trackmate import FeatureFilter
except ImportError:
    try:
        from fiji.plugin.trackmate.features import FeatureFilter
    except ImportError:
        from fiji.plugin.trackmate.gui import FeatureFilter

# HyperStackDisplayer moved package across TrackMate versions -> try each.
HyperStackDisplayer = None
try:
    from fiji.plugin.trackmate.visualization.hyperstack import (
        HyperStackDisplayer,
    )
except ImportError:
    try:
        from fiji.plugin.trackmate.visualization import HyperStackDisplayer
    except ImportError:
        pass  # overlay saving will be skipped

# Tracker factory moved package across TrackMate versions -> try each.
SparseLAPTrackerFactory = None
try:
    from fiji.plugin.trackmate.tracking.jaqaman import (
        SparseLAPTrackerFactory,
    )
except ImportError:
    try:
        from fiji.plugin.trackmate.tracking.sparselap import (
            SparseLAPTrackerFactory,
        )
    except ImportError:
        from fiji.plugin.trackmate.tracking import SparseLAPTrackerFactory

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

# Registered raw 53BP1 crops and probability maps nest under a genotype
# subfolder before class (same layout as 05_extract/07_QC_review):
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

# These are aggregate outputs across BOTH genotypes, so they live flat
# at BASE level. nucleus_id already encodes genotype (e.g.
# nucleus_WT_1_10_G1), so downstream scripts (MATLAB MSD, R properties)
# can split by genotype from that.
THRESH_CSV = os.path.join(BASE, "foci_thresholds.csv")
OUT_CSV = os.path.join(BASE, "foci_tracks.csv")
OUT_EDGES_CSV = os.path.join(BASE, "foci_edges.csv")
# QC: spot+track overlay saved per nucleus
OVERLAY_DIR = os.path.join(BASE, "foci_overlays")

RAW_FOCI_CH = 1     # 53BP1 channel in the raw crop      (1-based)
FOCI_PROB_CH = 1     # foci CLASS index in the prob map   (1-based)
N_CLASSES = 3     # total classes exported by ilastik
# ilastik interleaves: t0c0,t0c1,t0c2,t1c0,t1c1,t1c2...

GLOBAL_DEFAULT_PROB = 0.40   # fallback if a nucleus is missing from CSV

# --- detection / size filter ---
MIN_SIZE_PX = 4.0    # minimum focus area in px^2 (drops single-pixel noise)

# --- tracking (all distances in PIXELS) ---
LINKING_MAX_DISTANCE = 5.0   # max frame-to-frame focus displacement
GAP_CLOSING_MAX_DISTANCE = 5.0   # max displacement across a gap
MAX_FRAME_GAP = 2     # bridge up to N missing frames
ALLOW_SPLIT = True               # enable to detect foci split events
ALLOW_MERGE = True               # enable to detect foci merge events
SPLITTING_MAX_DISTANCE = 5.0     # only used if ALLOW_SPLIT = True
MERGING_MAX_DISTANCE = 5.0     # only used if ALLOW_MERGE = True

OVERLAY_SPOT_RADIUS = 5   # px, display only - adjust to match focus size

TEST_MODE = False
TEST_N = 2
# ────────────────────────────────────────────────────────────


def get_raw_processors(imp, ch):
    """Return one ImageProcessor per timepoint for channel ch of a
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
    """Extract foci-class frames from an ilastik interleaved multipage TIFF.
    foci_class_idx is 0-based (= FOCI_PROB_CH - 1)."""
    stack = imp.getStack()
    total = imp.getStackSize()
    procs = []
    i = foci_class_idx + 1   # 1-based
    while i <= total:
        procs.append(stack.getProcessor(i))
        i += n_classes
    return procs


def build_composite(raw_procs, prob_procs, nT, title):
    """C1 = raw 53BP1, C2 = foci probability, as a float hyperstack in
    pixel units. Float conversion preserves the raw values exactly."""
    w = raw_procs[0].getWidth()
    h = raw_procs[0].getHeight()
    st = ImageStack(w, h)
    for t in range(nT):
        st.addSlice(raw_procs[t].convertToFloat())    # channel 1
        st.addSlice(prob_procs[t].convertToFloat())   # channel 2
    imp = ImagePlus(title, st)
    imp.setDimensions(2, 1, nT)
    imp.setOpenAsHyperStack(True)
    cal = Calibration()
    cal.pixelWidth = 1.0
    cal.pixelHeight = 1.0
    cal.pixelDepth = 1.0
    cal.frameInterval = 1.0
    cal.setUnit("pixel")
    imp.setCalibration(cal)            # keep area in px^2, coords in px
    return imp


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
                IJ.log("  (no probability map) " + base)
    IJ.log("Found " + str(len(pairs)) + " raw/probability pairs.")
    return pairs


def load_thresholds():
    d = {}
    if not os.path.isfile(THRESH_CSV):
        IJ.log(
            "  ! threshold CSV not found, using global default for all: " +
            THRESH_CSV)
        return d
    f = open(THRESH_CSV, "r")
    try:
        lines = f.read().splitlines()
    finally:
        f.close()
    for line in lines[1:]:
        if not line.strip():
            continue
        parts = line.split(",")
        if len(parts) >= 3:
            try:
                d[parts[0]] = float(parts[2])
            except BaseException:
                pass
    return d


def fnum(v):
    """Format a TrackMate feature (java Double or None) for CSV."""
    if v is None:
        return "NA"
    try:
        return "%.4f" % float(v)
    except BaseException:
        return "NA"


def save_overlay_manually(model, raw_procs, nT, nuc_id, overlay_path):
    """Draw spots and tracks directly onto a copy of the raw 53BP1 stack
    using ImageJ ROI overlays, then flatten and save as RGB TIFF.
    Regular tracks: cyan spots, magenta lines.
    Tracks with split/merge events: blue spots, orange lines."""
    SPOT_COLOR_NORMAL = Color(0, 204, 204)      # cyan   - regular tracks
    TRACK_COLOR_NORMAL = Color(204, 0, 102)     # magenta - regular tracks
    SPOT_COLOR_EVENT = Color(0, 128, 255)       # blue - split/merge tracks
    TRACK_COLOR_EVENT = Color(255, 128, 0)     # orange  - split/merge tracks
    SPOT_RADIUS = OVERLAY_SPOT_RADIUS

    # --- identify tracks with at least one split or merge event ---
    event_track_ids = set()
    tm = model.getTrackModel()
    for edge in list(tm.edgeSet()):
        src = tm.getEdgeSource(edge)
        tgt = tm.getEdgeTarget(edge)
        src_tid = tm.trackIDOf(src)
        tgt_tid = tm.trackIDOf(tgt)
        if src_tid != tgt_tid:
            event_track_ids.add(src_tid)
            event_track_ids.add(tgt_tid)

    w = raw_procs[0].getWidth()
    h = raw_procs[0].getHeight()

    # build display stack (enhanced contrast for visibility)
    st = ImageStack(w, h)
    for ip in raw_procs[:nT]:
        st.addSlice(ip.duplicate().convertToShort(False))
    disp = ImagePlus(nuc_id + "_overlay", st)
    disp.setDimensions(1, 1, nT)
    disp.setOpenAsHyperStack(True)
    IJ.run(disp, "Enhance Contrast", "saturated=0.35 process_all use")

    ov = Overlay()
    tmodel = model.getTrackModel()

    # --- spots ---
    for tid in tmodel.trackIDs(True):
        spot_list = list(tmodel.trackSpots(tid))
        spot_list.sort(key=lambda s: s.getFeature('FRAME'))

        # choose colours based on whether this track has a split/merge
        has_event = tid in event_track_ids
        spot_col = SPOT_COLOR_EVENT if has_event else SPOT_COLOR_NORMAL
        line_col = TRACK_COLOR_EVENT if has_event else TRACK_COLOR_NORMAL

        for s in spot_list:
            t = int(s.getFeature('FRAME')) + 1   # 1-based slice
            if t < 1 or t > nT:
                continue
            cx = s.getFeature('POSITION_X')
            cy = s.getFeature('POSITION_Y')
            r = SPOT_RADIUS
            roi = OvalRoi(cx - r, cy - r, 2 * r, 2 * r)
            roi.setPosition(t)
            roi.setStrokeColor(spot_col)
            roi.setFillColor(None)      # outline only, no fill
            roi.setStrokeWidth(0.5)
            ov.add(roi)

        # --- track lines: drawn on ALL frames so full trajectory
        #     is always visible regardless of current frame ---
        for idx in range(len(spot_list) - 1):
            s1 = spot_list[idx]
            s2 = spot_list[idx + 1]
            line = Line(s1.getFeature('POSITION_X'),
                        s1.getFeature('POSITION_Y'),
                        s2.getFeature('POSITION_X'),
                        s2.getFeature('POSITION_Y'))
            # no setPosition() -> visible on every frame
            line.setStrokeColor(line_col)
            line.setStrokeWidth(0.5)
            ov.add(line)

    disp.setOverlay(ov)
    disp.show()

    # flatten all frames into RGB
    IJ.run(disp, "Flatten", "stack")
    flat = IJ.getImage()
    IJ.saveAsTiff(flat, overlay_path)
    flat.changes = False
    flat.close()
    disp.changes = False
    disp.close()
    IJ.log("    overlay saved: " + os.path.basename(overlay_path))


def track_nucleus(nuc_id, cell_class, raw_path, prob_path, frac):
    raw_imp = IJ.openImage(raw_path)
    prob_imp = IJ.openImage(prob_path)
    if raw_imp is None or prob_imp is None:
        IJ.log("  ! could not open images - skipping")
        return [], []

    raw_procs = get_raw_processors(raw_imp, RAW_FOCI_CH)
    prob_procs = get_prob_processors(prob_imp, FOCI_PROB_CH - 1, N_CLASSES)
    nT = min(len(raw_procs), len(prob_procs))
    if nT == 0:
        IJ.log("  ! no frames - skipping")
        return [], []

    bd = prob_imp.getBitDepth()
    scale = 1.0 if bd == 32 else (255.0 if bd == 8 else 65535.0)
    thr_value = frac * scale

    comp = build_composite(raw_procs, prob_procs, nT, nuc_id)

    model = Model()
    model.setLogger(Logger.VOID_LOGGER)

    settings = Settings(comp)

    # ---- detector: threshold on the probability channel (C2) ----
    settings.detectorFactory = ThresholdDetectorFactory()
    ds = settings.detectorFactory.getDefaultSettings()
    ds.put('TARGET_CHANNEL', 2)
    ds.put('INTENSITY_THRESHOLD', float(thr_value))
    ds.put('SIMPLIFY_CONTOURS', True)
    settings.detectorSettings = ds

    # ---- tracker: LAP with gap-closing ----
    settings.trackerFactory = SparseLAPTrackerFactory()
    ts = settings.trackerFactory.getDefaultSettings()
    ts.put('LINKING_MAX_DISTANCE', float(LINKING_MAX_DISTANCE))
    ts.put('GAP_CLOSING_MAX_DISTANCE', float(GAP_CLOSING_MAX_DISTANCE))
    ts.put('MAX_FRAME_GAP', int(MAX_FRAME_GAP))
    ts.put('ALLOW_GAP_CLOSING', True)
    ts.put('ALLOW_TRACK_SPLITTING', bool(ALLOW_SPLIT))
    ts.put('SPLITTING_MAX_DISTANCE', float(SPLITTING_MAX_DISTANCE))
    ts.put('ALLOW_TRACK_MERGING', bool(ALLOW_MERGE))
    ts.put('MERGING_MAX_DISTANCE', float(MERGING_MAX_DISTANCE))
    settings.trackerSettings = ts

    # area + per-channel intensity features
    settings.addAllAnalyzers()

    # size filter on the AREA feature (px^2, because calibration is pixel)
    settings.addSpotFilter(FeatureFilter('AREA', float(MIN_SIZE_PX), True))

    trackmate = TrackMate(model, settings)
    if not trackmate.checkInput():
        IJ.log("  ! checkInput failed: " + str(trackmate.getErrorMessage()))
        return [], []
    if not trackmate.process():
        IJ.log("  ! process failed: " + str(trackmate.getErrorMessage()))
        return [], []

    tmodel = model.getTrackModel()
    track_ids = tmodel.trackIDs(True)   # visible (filtered) tracks only

    rows = []
    n_spots = 0
    for tid in track_ids:
        spot_list = list(tmodel.trackSpots(tid))
        spot_list.sort(key=lambda s: s.getFeature('FRAME'))
        for s in spot_list:
            rows.append((
                nuc_id, cell_class, str(tid),
                str(int(s.getFeature('FRAME'))),     # 0-based TrackMate frame
                fnum(s.getFeature('POSITION_X')),
                fnum(s.getFeature('POSITION_Y')),
                fnum(s.getFeature('AREA')),
                fnum(s.getFeature('MEAN_INTENSITY_CH1')),   # raw 53BP1
                fnum(s.getFeature('TOTAL_INTENSITY_CH1')),  # raw 53BP1
                fnum(s.getFeature('MEAN_INTENSITY_CH2')),   # probability
            ))
            n_spots += 1

    # ---- extract edge events (split / merge / gap / normal) ----
    edge_rows = []
    for edge in list(tmodel.edgeSet()):
        src = tmodel.getEdgeSource(edge)
        tgt = tmodel.getEdgeTarget(edge)
        # ensure src is earlier in time
        if src.getFeature("FRAME") > tgt.getFeature("FRAME"):
            src, tgt = tgt, src
        src_frame = int(src.getFeature("FRAME"))
        tgt_frame = int(tgt.getFeature("FRAME"))
        src_tid = str(tmodel.trackIDOf(src))
        tgt_tid = str(tmodel.trackIDOf(tgt))
        # classify event type
        frame_gap = tgt_frame - src_frame
        if src_tid != tgt_tid:
            # different track IDs -> split or merge
            src_out = sum(
                1 for e in list(tmodel.edgesOf(src))
                if int(tmodel.getEdgeSource(e).getFeature("FRAME"))
                <= src_frame
                and int(tmodel.getEdgeTarget(e).getFeature("FRAME"))
                > src_frame
            )
            if src_out > 1:
                event_type = "SPLIT"
            else:
                event_type = "MERGE"
        elif frame_gap > 1:
            event_type = "GAP"
        else:
            event_type = "NORMAL"
        edge_rows.append((
            nuc_id, cell_class,
            src_tid, tgt_tid,
            str(src_frame), str(tgt_frame),
            event_type
        ))

    n_splits = sum(1 for r in edge_rows if r[6] == "SPLIT")
    n_merges = sum(1 for r in edge_rows if r[6] == "MERGE")
    IJ.log("    tracks=" + str(len(track_ids)) + "  spots=" + str(n_spots) +
           "  splits=" + str(n_splits) + "  merges=" + str(n_merges) +
           "  (thr=" + ("%.2f" % frac) + ")")

    # ---- save spot+track overlay on raw 53BP1 ----
    try:
        if not os.path.isdir(OVERLAY_DIR):
            os.makedirs(OVERLAY_DIR)
        overlay_path = os.path.join(OVERLAY_DIR, nuc_id + "_overlay.tif")
        save_overlay_manually(model, raw_procs, nT, nuc_id, overlay_path)
    except Exception, oe:
        IJ.log("    (overlay save failed: " + str(oe) + ")")

    return rows, edge_rows


HEADER = ("nucleus_id,cell_class,track_id,frame,x_px,y_px,area_px2,"
          "mean_int_raw,total_int_raw,mean_prob\n")
EDGE_HEADER = ("nucleus_id,cell_class,source_track_id,target_track_id,"
               "source_frame,target_frame,event_type\n")


def main():
    IJ.log("\n=== Foci tracking ===")
    pairs = find_pairs()
    if not pairs:
        IJ.log("No pairs found. Check the path constants.")
        return
    if TEST_MODE:
        pairs = pairs[:TEST_N]
        IJ.log("TEST_MODE on: tracking " +
               str(len(pairs)) + " nucleus/nuclei.")

    thresholds = load_thresholds()

    # fresh output files with headers
    out = open(OUT_CSV, "w")
    out.write(HEADER)
    out.close()
    out_e = open(OUT_EDGES_CSV, "w")
    out_e.write(EDGE_HEADER)
    out_e.close()

    n = len(pairs)
    for i, (nuc_id, cell_class, raw_path, prob_path) in enumerate(pairs):
        IJ.log("[" + str(i + 1) + "/" + str(n) + "] " +
               nuc_id + " (" + cell_class + ")")
        frac = thresholds.get(nuc_id, GLOBAL_DEFAULT_PROB)
        if nuc_id not in thresholds:
            IJ.log("    (no saved threshold - using default " +
                   ("%.2f" % GLOBAL_DEFAULT_PROB) + ")")
        try:
            rows, edge_rows = track_nucleus(
                nuc_id, cell_class, raw_path, prob_path, frac)
        except Exception, e:
            IJ.log("  ! error on " + nuc_id + ": " + str(e))
            rows = []
            edge_rows = []
        if rows:
            out = open(OUT_CSV, "a")
            try:
                for r in rows:
                    out.write(",".join(r) + "\n")
            finally:
                out.close()
        if edge_rows:
            out_e = open(OUT_EDGES_CSV, "a")
            try:
                for r in edge_rows:
                    out_e.write(",".join(r) + "\n")
            finally:
                out_e.close()

    IJ.log("Done. Tracks CSV:  " + OUT_CSV)
    IJ.log("      Edges CSV:   " + OUT_EDGES_CSV)


main()
