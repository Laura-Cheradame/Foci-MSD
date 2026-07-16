# ============================================================
# 02b_QC_Visualise_Classification.py
# ------------------------------------------------------------
# Purpose : Overlay GMM cell cycle classification on the
#           original timelapse.
#             Blue   = stable G1
#             Orange = stable S/G2
#             Grey   = had at least one ambiguous frame
#             White  = discarded because class switched
#
# Input   : nuclei_stable.csv, nuclei_classified.csv
#           (from 02_classify_geminin.R)
#           The original hyperstack must be open in Fiji.
#
# Output  : Overlay drawn directly on the active image (not saved to disk;
#           use File > Save As if you want to keep it).
#
# Next step : 03_crop_for_registration.py
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

from collections import defaultdict

from ij import IJ
from ij.gui import OvalRoi, Overlay, TextRoi
from ij.io import OpenDialog
from java.awt import Color, Font

CIRCLE_RADIUS = 35

# ── PATH CONFIG ───────────────────────────────────────────────
# No hardcoded paths: select both CSVs interactively.
od1 = OpenDialog("Select nuclei_stable.csv", None)
STABLE_CSV = od1.getPath()
if STABLE_CSV is None:
    raise RuntimeError("No nuclei_stable.csv selected - aborting.")

od2 = OpenDialog("Select nuclei_classified.csv", None)
CLASSIFIED_CSV = od2.getPath()
if CLASSIFIED_CSV is None:
    raise RuntimeError("No nuclei_classified.csv selected - aborting.")

# ────────────────────────────────────────────────────────────
imp = IJ.getImage()
overlay = Overlay()


def read_csv(path):
    with open(path, "r") as f:
        lines = f.read().strip().split("\n")
    header = [h.strip().strip('"') for h in lines[0].split(",")]
    rows = []
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = [v.strip().strip('"') for v in line.split(",")]
        rows.append(dict(zip(header, fields)))
    return rows


stable = read_csv(STABLE_CSV)
classified = read_csv(CLASSIFIED_CSV)

# Stable TrackIDs
stable_ids = set(int(r["TrackID"]) for r in stable)

# For each non-stable track, determine WHY it was discarded:
# collect all classes seen per track
track_classes = defaultdict(set)
for row in classified:
    track_classes[int(row["TrackID"])].add(row["Class"].strip())


# A track is "ambiguous" if it ever had an ambiguous frame
# A track is "switcher" if it had >1 non-ambiguous class (and no ambiguous)
def discard_reason(track_id):
    classes = track_classes[track_id]
    if "ambiguous" in classes:
        return "ambiguous"
    non_amb = classes - {"ambiguous"}
    if len(non_amb) > 1:
        return "switcher"
    return "other"   # e.g. incomplete track (< 25 frames)


IJ.log("Stable tracks : " + str(len(stable_ids)))
IJ.log("Total tracks  : " + str(len(track_classes)))


def add_roi(x, y, frame, label_text, colour):
    roi = OvalRoi(x - CIRCLE_RADIUS, y - CIRCLE_RADIUS,
                  CIRCLE_RADIUS * 2, CIRCLE_RADIUS * 2)
    roi.setStrokeColor(colour)
    roi.setStrokeWidth(2)
    roi.setPosition(0, 1, frame)
    overlay.add(roi)

    lbl = TextRoi(x + CIRCLE_RADIUS + 2, y - 8,
                  label_text, Font("SansSerif", Font.PLAIN, 11))
    lbl.setStrokeColor(colour)
    lbl.setPosition(0, 1, frame)
    overlay.add(lbl)


for row in classified:
    track = int(row["TrackID"])
    frame = int(row["Frame"])
    x = float(row["X"])
    y = float(row["Y"])
    cls = row["Class"].strip()

    if track in stable_ids:
        # Stable nucleus — colour by class
        if cls == "G1":
            colour = Color(100, 149, 237)    # blue
        else:
            colour = Color(242, 142, 43)     # orange
        label_text = str(track)

    else:
        reason = discard_reason(track)
        if reason == "ambiguous":
            colour = Color(255, 153, 153)  # red
            label_text = str(track) + " ?"      # ? = ambiguous
        elif reason == "switcher":
            colour = Color(254, 153, 255)   # purple
            label_text = str(track) + " ~"      # ~ = switched
        else:
            colour = Color(200, 200, 200)  # light grey = incomplete
            label_text = str(track) + " -"      # - = incomplete track

    add_roi(x, y, frame, label_text, colour)

imp.setOverlay(overlay)
imp.updateAndDraw()

IJ.log("Overlay complete.")
IJ.log("Blue   = stable G1")
IJ.log("Orange = stable S/G2")
IJ.log("Red   (?) = had ambiguous frame(s)")
IJ.log("Purple  (~) = class switched")
IJ.log("Light grey (-) = incomplete track (< 25 frames)")
