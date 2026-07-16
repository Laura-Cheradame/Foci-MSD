# ============================================================
# 01_trackmate_cellpose.py
# ------------------------------------------------------------
# Purpose : Detect and track nuclei using Cellpose + TrackMate,
#           export per-nucleus centroids and geminin intensities
#           to CSV, export per-track ROI zips (Cellpose contours
#           in pixel coordinates), and save a QC overlay TIFF.
#
# Input   : Hyperstack open in Fiji (3ch x 1z x 25t)
#             ch1 = 53BP1, ch2 = H2B, ch3 = geminin
#           Image must have NO spatial calibration (pixel = 1).
#           Remove calibration via Image > Properties before running.
#
# Output  : <OUTPUT_DIR>/trackmate_nuclei.csv   (centroid + intensities,
#           pixels)
#           <OUTPUT_DIR>/rois/track_<ID>.zip    (per-track Cellpose ROIs,
#           pixels)
#           <OUTPUT_DIR>/trackmate_overlay.tif  (QC overlay)
#
# Note    : All coordinates are in pixels throughout the pipeline.
#           Physical units (um, seconds) are applied at the MSD
#           calculation step using PIXEL_SIZE and FRAME_INTERVAL.
#
# Next step : 02_classify_geminin.R
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

import os

from fiji.plugin.trackmate import Logger, Model, Settings, TrackMate
from fiji.plugin.trackmate.cellpose import CellposeDetectorFactory
from fiji.plugin.trackmate.features import FeatureFilter
from fiji.plugin.trackmate.tracking.jaqaman import (
    SimpleSparseLAPTrackerFactory,
)
from ij import IJ
from ij.gui import OvalRoi, PolygonRoi, Roi
from ij.io import DirectoryChooser
from ij.plugin.frame import RoiManager

# ── PATH CONFIG ─────────────────────────────────────────────
# OUTPUT_DIR is resolved in this order:
#   1) the PIPELINE_OUTPUT_DIR environment variable, if set
#   2) an interactive folder-chooser dialog
# This keeps the script free of machine-specific hardcoded paths.


def get_output_dir():
    out_dir = os.environ.get("PIPELINE_OUTPUT_DIR")
    if not out_dir:
        dc = DirectoryChooser(
            "Select the output folder for this acquisition")
        out_dir = dc.getDirectory()
        if out_dir is None:
            raise RuntimeError("No output folder selected - aborting.")
    return out_dir.rstrip("\\/") + "/"


OUTPUT_DIR = get_output_dir()

# ── PARAMETERS ──────────────────────────────────────────────
CH_H2B = 2
CH_GEMININ = 3

CONDA_ENV = "cellpose"
CELLPOSE_MODEL = "cyto3"
CELL_DIAMETER = 70.0     # pixels (image must be uncalibrated)
USE_GPU = True

LINKING_MAX_DIST = 70.0  # pixels
GAP_CLOSING_DIST = 70.0  # pixels
MAX_GAP_FRAMES = 2

SPOT_FILTER_FEATURE = "MEAN_INTENSITY_CH1"
SPOT_FILTER_THRESHOLD = 112
SPOT_FILTER_ABOVE = True

# True = export ROI + CSV for first track only, display ROI overlay
# for visual check. Set False for full batch export.
TEST_MODE = False
# ────────────────────────────────────────────────────────────

# ── GET SOURCE IMAGE ─────────────────────────────────────────
imp = IJ.getImage()
IJ.log("Source: " + imp.getTitle())
IJ.log("Dimensions: " +
       str(imp.getNChannels()) + "ch x " +
       str(imp.getNSlices()) + "z x " +
       str(imp.getNFrames()) + "t")

# Verify image is uncalibrated
cal = imp.getCalibration()
if abs(cal.pixelWidth - 1.0) > 0.001:
    IJ.log(
        "WARNING: image appears calibrated (pixelWidth=%.4f)." %
        cal.pixelWidth)
    IJ.log(
        "  Remove calibration via Image > Properties "
        "(set pixel width/height to 1)")
    IJ.log(
        "  before running this script, or coordinates will be in microns.")

# ── MODEL + SETTINGS ─────────────────────────────────────────
model = Model()
model.setLogger(Logger.IJ_LOGGER)
settings = Settings(imp)

# -- Cellpose detector ----------------------------------------
settings.detectorFactory = CellposeDetectorFactory()
settings.detectorSettings = {
    "CONDA_ENV": CONDA_ENV,
    "CELLPOSE_MODEL": CELLPOSE_MODEL,
    "CELLPOSE_MODEL_FILEPATH": u"",
    "PRETRAINED_OR_CUSTOM": u"CELLPOSE_MODEL",
    "TARGET_CHANNEL": str(CH_H2B),
    "OPTIONAL_CHANNEL_2": u"0",
    "CELL_DIAMETER": CELL_DIAMETER,
    "USE_GPU": USE_GPU,
    "SIMPLIFY_CONTOURS": True,
}

# -- Spot filter: 53BP1 mean intensity above threshold --------
settings.addSpotFilter(FeatureFilter(SPOT_FILTER_FEATURE,
                                     SPOT_FILTER_THRESHOLD,
                                     SPOT_FILTER_ABOVE))

# -- Simple LAP tracker ---------------------------------------
settings.trackerFactory = SimpleSparseLAPTrackerFactory()
settings.trackerSettings = settings.trackerFactory.getDefaultSettings()
settings.trackerSettings["LINKING_MAX_DISTANCE"] = LINKING_MAX_DIST
settings.trackerSettings["GAP_CLOSING_MAX_DISTANCE"] = GAP_CLOSING_DIST
settings.trackerSettings["MAX_FRAME_GAP"] = MAX_GAP_FRAMES

settings.addAllAnalyzers()

# ── RUN TRACKMATE ────────────────────────────────────────────
IJ.log("Running TrackMate + Cellpose...")
trackmate = TrackMate(model, settings)

if not trackmate.checkInput():
    IJ.error("Input error: " + trackmate.getErrorMessage())
    raise RuntimeError(trackmate.getErrorMessage())

if not trackmate.process():
    IJ.error("Process error: " + trackmate.getErrorMessage())
    raise RuntimeError(trackmate.getErrorMessage())

IJ.log("TrackMate done.")

# ── EXTRACT + WRITE CSV ───────────────────────────────────────
# With uncalibrated image, getDoublePosition() returns pixels.
h2b_feat = "MEAN_INTENSITY_CH" + str(CH_H2B)
geminin_feat = "MEAN_INTENSITY_CH" + str(CH_GEMININ)
area_feat = "AREA"

tm = model.getTrackModel()
visible_track_ids = tm.trackIDs(True)
IJ.log("Visible tracks: " + str(len(visible_track_ids)))

export_ids = sorted(visible_track_ids)
if TEST_MODE:
    export_ids = export_ids[:1]
    IJ.log("TEST MODE: exporting track " + str(export_ids))

rows = ["TrackID,Frame,X,Y,Area,H2B_Mean,Geminin_Mean"]
for trackID in export_ids:
    spots = list(tm.trackSpots(trackID))
    spots.sort(key=lambda s: s.getFeature("FRAME"))
    for spot in spots:
        frame = int(spot.getFeature("FRAME")) + 1
        x = spot.getDoublePosition(0)   # pixels (uncalibrated)
        y = spot.getDoublePosition(1)
        area = spot.getFeature(area_feat) or 0.0
        h2b = spot.getFeature(h2b_feat) or 0.0
        geminin = spot.getFeature(geminin_feat) or 0.0
        rows.append("%d,%d,%.2f,%.2f,%.1f,%.4f,%.4f" %
                    (trackID, frame, x, y, area, h2b, geminin))

csv_path = OUTPUT_DIR + "trackmate_nuclei.csv"
with open(csv_path, "w") as f:
    f.write("\n".join(rows))

IJ.log("CSV saved: " + csv_path)
IJ.log("Total entries: " + str(len(rows) - 1))

# ── EXPORT ROIs PER TRACK PER FRAME ──────────────────────────
# With uncalibrated image, getDoublePosition() and spot_roi
# offsets are all in pixels — no conversion needed.

roi_dir = OUTPUT_DIR + "rois"
if not os.path.exists(roi_dir):
    os.makedirs(roi_dir)

IJ.log("Exporting ROIs per track...")

for trackID in export_ids:
    spots = list(tm.trackSpots(trackID))
    spots.sort(key=lambda s: s.getFeature("FRAME"))

    rm = RoiManager.getInstance()
    if rm is None:
        rm = RoiManager()
    rm.reset()

    for spot in spots:
        frame = int(spot.getFeature("FRAME")) + 1   # 1-based

        spot_roi = spot.getRoi()
        if spot_roi is None:
            # Fallback: circular ROI from spot radius
            r = spot.getFeature("RADIUS")
            cx = spot.getDoublePosition(0)
            cy = spot.getDoublePosition(1)
            roi = OvalRoi(cx - r, cy - r, r * 2, r * 2)
        else:
            # Cellpose polygon — centroid + offsets all in pixels
            cx = spot.getDoublePosition(0)
            cy = spot.getDoublePosition(1)
            xp = spot_roi.x   # relative x offsets (pixels)
            yp = spot_roi.y   # relative y offsets (pixels)
            xabs = [cx + xi for xi in xp]
            yabs = [cy + yi for yi in yp]
            roi = PolygonRoi(
                [float(v) for v in xabs],
                [float(v) for v in yabs],
                len(xabs), Roi.POLYGON
            )

        roi.setName("t" + str(frame))
        roi.setPosition(0, 1, frame)
        rm.addRoi(roi)

    zip_path = roi_dir + "/track_" + str(trackID) + ".zip"
    rm.runCommand("Save", zip_path)
    IJ.log("  Saved ROI zip: " + zip_path)

    # In TEST_MODE: show the ROIs on the image for visual check
    if TEST_MODE:
        IJ.log("TEST MODE: displaying ROIs for track " + str(trackID))
        IJ.log(
            "  Scroll through frames and verify ROI sits on the nucleus.")
        IJ.log(
            "  If correct, set TEST_MODE = False and re-run for full "
            "export.")
        rm.runCommand("Show All")
    else:
        rm.reset()

IJ.log("ROIs saved to: " + roi_dir)

if TEST_MODE:
    IJ.showMessage("Test mode",
                   "ROIs for track " + str(export_ids[0]) + " displayed.\n\n" +
                   "Scroll through frames and verify the ROI\n" +
                   "sits correctly on the nucleus in every frame.\n\n" +
                   "If correct, set TEST_MODE = False and re-run.")
else:
    # ── EXPORT OVERLAY IMAGE FOR VISUAL QC ───────────────────
    from fiji.plugin.trackmate.visualization.hyperstack import (
        HyperStackDisplayer,
    )
    from fiji.plugin.trackmate.gui.displaysettings import DisplaySettingsIO
    from fiji.plugin.trackmate.action import CaptureOverlayAction
    from fiji.plugin.trackmate import SelectionModel

    sm = SelectionModel(model)
    ds = DisplaySettingsIO.readUserDefault()
    displayer = HyperStackDisplayer(model, sm, imp, ds)
    displayer.render()
    displayer.refresh()

    overlay_imp = CaptureOverlayAction.capture(
        trackmate, 0, imp.getNFrames() - 1, Logger.IJ_LOGGER)
    overlay_imp.setTitle("TrackMate_overlay")

    overlay_path = OUTPUT_DIR + "trackmate_overlay.tif"
    IJ.saveAs(overlay_imp, "Tiff", overlay_path)
    IJ.log("Overlay saved: " + overlay_path)

    IJ.showMessage("Done",
                   "TrackMate complete.\n\n" +
                   str(len(visible_track_ids)) + " tracks\n" +
                   str(len(rows) - 1) + " nucleus-frame entries\n\n" +
                   "CSV: " + csv_path + "\n\n" +
                   "Next: run 02_classify_geminin.R")
