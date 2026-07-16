# ============================================================
# 03_crop_for_registration.py
# ------------------------------------------------------------
# Purpose : Read the stable nucleus list from 02_classify_geminin.R,
#           crop a fixed-size ROI around each nucleus centroid in
#           every frame, mask out neighbouring nuclei using the
#           per-frame Cellpose PolygonRois saved by
#           01_trackmate_cellpose.py, and save per-nucleus
#           hyperstacks ready for registration.
#
# Input   : nuclei_stable.csv  (from 02_classify_geminin.R)
#             required columns: TrackID, Frame, X, Y, Class
#             X/Y are in pixel coordinates (image must be uncalibrated).
#           rois/track_<TrackID>.zip  (from 01_trackmate_cellpose.py)
#             one PolygonRoi per frame, vertices in pixel coordinates.
#           The original hyperstack must be open and active.
#           Image must have NO spatial calibration (pixel = 1).
#
# Output  : crops/<Class>/nucleus_<GENOTYPE>_<EXPERIMENT>_<TrackID>
#           _<Class>.tif
#           2-channel (53BP1 + H2B) hyperstack, ROI_SIZE x ROI_SIZE x
#           N_FRAMES t
#           ch1 = 53BP1, ch2 = H2B
#           Pixels outside the dilated Cellpose ROI are zeroed
#           in both channels to remove neighbouring nuclei.
#
# Note    : All coordinates are in pixels. Physical calibration
#           (PIXEL_SIZE, FRAME_INTERVAL) is applied at the MSD
#           calculation step, not here.
#           GENOTYPE and EXPERIMENT identify the current acquisition
#           and are not paths — set them manually per run below.
#
# Next step : 04_register_crops.py to batch-register all crops using
#             MultiStackReg (Rigid Body) on ch2 (H2B), then apply the
#             transforms to ch1 (53BP1).
# Run in    : Fiji Script Editor (language = Python / Jython)
# ============================================================

import csv
import os
import time

from ij import IJ, ImagePlus, ImageStack, WindowManager
from ij.io import OpenDialog
from ij.measure import Calibration
from ij.plugin import HyperStackConverter
from ij.plugin.frame import RoiManager
from ij.process import ByteProcessor, ShortProcessor
from java.awt import Polygon

# ── PARAMETERS ────────────────────────────────────────────────
CH_53BP1 = 1
CH_H2B = 2
N_FRAMES = 25
ROI_SIZE = 150   # pixels -- defines output crop size

PIXEL_SIZE = 0.1816       # um/pixel -- stored in output calibration only
FRAME_INTERVAL = 300.0    # seconds between frames (5 min)

ENABLE_MASKING = True
MASK_DILATION = 2     # px to expand ROI before zeroing background

# True = first 2 tracks, shows mask image, output to crops_test/
TEST_MODE = False

# Per-acquisition identifiers - not paths, set manually for each run.
GENOTYPE = "KO"     # "WT" or "KO"
EXPERIMENT = "1"    # "1", "2", "3", ...
# ────────────────────────────────────────────────────────────

half = ROI_SIZE / 2

# Close any mask windows left open from a previous test run
for title in list(WindowManager.getImageTitles()):
    if title.startswith("MASK_track"):
        WindowManager.getImage(title).close()

orig = IJ.getImage()
W = orig.getWidth()
H = orig.getHeight()
print("Source image: " + orig.getTitle() +
      "  (" + str(W) + " x " + str(H) + ")")

# Verify image is uncalibrated
cal_orig = orig.getCalibration()
if abs(cal_orig.pixelWidth - 1.0) > 0.001:
    print("WARNING: image appears calibrated (pixelWidth=%.4f)."
          % cal_orig.pixelWidth)
    print("  Remove calibration via Image > Properties before running.")

# ── PATH CONFIG ───────────────────────────────────────────────
# No hardcoded paths: select nuclei_stable.csv interactively;
# the ROIs folder and output folder are derived from its location.
od = OpenDialog("Select nuclei_stable.csv", None)
csvPath = od.getPath()
if csvPath is None:
    raise RuntimeError("No CSV selected - aborting.")

roisDir = os.path.join(os.path.dirname(csvPath), "rois")
outDir = os.path.join(
    os.path.dirname(csvPath), "crops_test" if TEST_MODE else "crops")
if not os.path.exists(outDir):
    os.makedirs(outDir)

# -- READ CSV ------------------------------------------------
tracks = {}
classes = {}

with open(csvPath, "r") as f:
    reader = csv.DictReader(f)
    reader.fieldnames = [k.strip().strip('"') for k in reader.fieldnames]
    for row in reader:
        tid = int(row["TrackID"])
        fr = int(row["Frame"])
        x = float(row["X"])
        y = float(row["Y"])
        cls = row["Class"].strip().strip('"')
        if tid not in tracks:
            tracks[tid] = {}
            classes[tid] = cls
        tracks[tid][fr] = (x, y)

all_tids = sorted(tracks.keys())
if TEST_MODE:
    all_tids = all_tids[:2]
    print("TEST MODE: processing tracks " + str(all_tids))
else:
    print("Stable tracks: " + str(len(tracks)))

# -- DIAGNOSTIC: print raw coordinates for first 2 tracks ---
print("\n--- COORDINATE DIAGNOSTIC ---")
for tid in all_tids:
    for fr in sorted(tracks[tid].keys())[:3]:
        x, y = tracks[tid][fr]
        print("  Track %d frame %d: x=%.2f y=%.2f  (image is %d x %d px)" % (
              tid, fr, x, y, W, H))
print("--- END DIAGNOSTIC ---\n")

# -- PRE-LOAD ALL FRAME PROCESSORS ---------------------------
print("Pre-loading all frame processors...")
t_preload = time.time()
frames_bp1 = {}
frames_h2b = {}
for fr in range(1, N_FRAMES + 1):
    orig.setPosition(CH_53BP1, 1, fr)
    frames_bp1[fr] = orig.getProcessor().duplicate()
    orig.setPosition(CH_H2B, 1, fr)
    frames_h2b[fr] = orig.getProcessor().duplicate()
print("Pre-loaded %d frames in %.1fs\n" % (N_FRAMES, time.time() - t_preload))


# ── HELPERS ────────────────────────────────────────────────────
def interpolate_centroids(centroid_map):
    xs = [-1.0] * (N_FRAMES + 1)
    ys = [-1.0] * (N_FRAMES + 1)
    for fr, (x, y) in centroid_map.items():
        xs[fr] = x
        ys[fr] = y
    for fr in range(1, N_FRAMES + 1):
        if xs[fr] >= 0:
            continue
        prev = next_f = -1
        for f2 in range(fr - 1, 0, -1):
            if xs[f2] >= 0:
                prev = f2
                break
        for f2 in range(fr + 1, N_FRAMES + 1):
            if xs[f2] >= 0:
                next_f = f2
                break
        if prev >= 0 and next_f >= 0:
            t = float(fr - prev) / (next_f - prev)
            xs[fr] = xs[prev] + t * (xs[next_f] - xs[prev])
            ys[fr] = ys[prev] + t * (ys[next_f] - ys[prev])
        elif prev >= 0:
            xs[fr] = xs[prev]
            ys[fr] = ys[prev]
        elif next_f >= 0:
            xs[fr] = xs[next_f]
            ys[fr] = ys[next_f]
    return xs, ys


def too_close_to_edge(xs, ys):
    for fr in range(1, N_FRAMES + 1):
        if xs[fr] < 0:
            continue
        if xs[fr] < half or xs[fr] > W - half or \
           ys[fr] < half or ys[fr] > H - half:
            return True, fr, xs[fr], ys[fr]
    return False, -1, -1, -1


def load_roi_zip(zip_path):
    rm = RoiManager.getInstance()
    if rm is None:
        rm = RoiManager()
    rm.reset()
    rm.runCommand("Open", zip_path)
    roi_map = {}
    for i in range(rm.getCount()):
        roi_map[i + 1] = rm.getRoi(i)
    rm.reset()
    return roi_map


def make_mask_ip(roi, x0, y0, roi_size, dilation):
    fp = roi.getFloatPolygon()
    npts = fp.npoints

    poly = Polygon()
    for i in range(npts):
        vx = int(round(fp.xpoints[i] - x0))
        vy = int(round(fp.ypoints[i] - y0))
        poly.addPoint(vx, vy)

    mask_ip = ByteProcessor(roi_size, roi_size)
    mask_ip.setColor(255)
    mask_ip.fillPolygon(poly)

    # Dilate: invert -> dilate -> invert to expand white region
    mask_ip.invert()
    for _ in range(dilation):
        mask_ip.dilate()
    mask_ip.invert()

    return mask_ip


def apply_mask(ip, mask_ip):
    # Direct array access via getPixels() — faster than get()/set().
    # Java bytes are signed in Jython so use & 0xff to get unsigned value.
    crop_pixels = ip.getPixels()
    mask_pixels = mask_ip.getPixels()
    for idx in range(len(mask_pixels)):
        if (mask_pixels[idx] & 0xff) == 0:
            crop_pixels[idx] = 0


# ── CROP LOOP ─────────────────────────────────────────────────
for ti, tid in enumerate(all_tids):
    t_track_start = time.time()
    cls = classes[tid]
    IJ.showProgress(ti + 1, len(all_tids))

    xs, ys = interpolate_centroids(tracks[tid])

    bad, bad_fr, bad_x, bad_y = too_close_to_edge(xs, ys)
    if bad:
        print("  Skipping track " + str(tid) + ": frame " + str(bad_fr) +
              " too close to edge (x=%.1f y=%.1f)" % (bad_x, bad_y))
        continue

    roi_map = {}
    using_mask = False
    if ENABLE_MASKING:
        t0 = time.time()
        zip_path = os.path.join(roisDir, "track_" + str(tid) + ".zip")
        if os.path.exists(zip_path):
            roi_map = load_roi_zip(zip_path)
            using_mask = True
            print("  Track %d: loaded %d ROIs in %.1fs" %
                  (tid, len(roi_map), time.time() - t0))
        else:
            print("  Track " + str(tid) + ": no ROI zip - unmasked")

    stack_bp1 = ImageStack(ROI_SIZE, ROI_SIZE)
    stack_h2b = ImageStack(ROI_SIZE, ROI_SIZE)

    if TEST_MODE and using_mask:
        stack_mask = ImageStack(ROI_SIZE, ROI_SIZE)

    t1 = time.time()
    for fr in range(1, N_FRAMES + 1):
        if xs[fr] < 0:
            print("  Warning: track " + str(tid) + " missing frame " + str(fr))
            stack_bp1.addSlice(ShortProcessor(ROI_SIZE, ROI_SIZE))
            stack_h2b.addSlice(ShortProcessor(ROI_SIZE, ROI_SIZE))
            if TEST_MODE and using_mask:
                stack_mask.addSlice(ByteProcessor(ROI_SIZE, ROI_SIZE))
            continue

        x0 = int(round(xs[fr] - half))
        y0 = int(round(ys[fr] - half))

        # Crop from pre-loaded processors
        frames_bp1[fr].setRoi(x0, y0, ROI_SIZE, ROI_SIZE)
        ip_bp1 = frames_bp1[fr].crop()
        frames_h2b[fr].setRoi(x0, y0, ROI_SIZE, ROI_SIZE)
        ip_h2b = frames_h2b[fr].crop()

        if using_mask and fr in roi_map:
            mask_ip = make_mask_ip(
                roi_map[fr], x0, y0, ROI_SIZE, MASK_DILATION)

            if ti == 0 and fr == 1:
                nonzero = sum(
                    1 for i in range(
                        ROI_SIZE *
                        ROI_SIZE) if mask_ip.get(i) > 0)
                print(
                    "  MASK CHECK frame 1: filled=%d px (out of %d total)" %
                    (nonzero, ROI_SIZE * ROI_SIZE))

            apply_mask(ip_bp1, mask_ip)
            apply_mask(ip_h2b, mask_ip)

            if TEST_MODE:
                stack_mask.addSlice(mask_ip)
        else:
            if using_mask:
                print(
                    "  Warning: no ROI for track " +
                    str(tid) +
                    " frame " +
                    str(fr))
            if TEST_MODE and using_mask:
                stack_mask.addSlice(ByteProcessor(ROI_SIZE, ROI_SIZE))

        stack_bp1.addSlice(ip_bp1)
        stack_h2b.addSlice(ip_h2b)

    print("  Frame loop: %.1fs" % (time.time() - t1))

    if TEST_MODE and using_mask:
        mask_imp = ImagePlus("MASK_track" + str(tid), stack_mask)
        mask_imp.show()
        print("  Mask stack displayed for track " + str(tid) +
              " - scroll through all 25 frames to verify fill")

    merged_stack = ImageStack(ROI_SIZE, ROI_SIZE)
    for fr in range(N_FRAMES):
        merged_stack.addSlice(stack_bp1.getProcessor(fr + 1))
        merged_stack.addSlice(stack_h2b.getProcessor(fr + 1))

    imp = ImagePlus(
        "nucleus_" +
        GENOTYPE +
        "_" +
        EXPERIMENT +
        "_" +
        str(tid) +
        "_" +
        cls,
        merged_stack)
    imp = HyperStackConverter.toHyperStack(
        imp, 2, 1, N_FRAMES, "xyzct", "Composite")

    cal = Calibration()
    cal.pixelWidth = PIXEL_SIZE
    cal.pixelHeight = PIXEL_SIZE
    cal.pixelDepth = 1.0
    cal.setUnit("um")
    cal.frameInterval = FRAME_INTERVAL
    cal.setTimeUnit("sec")
    imp.setCalibration(cal)

    class_dir = os.path.join(outDir, cls)
    if not os.path.exists(class_dir):
        os.makedirs(class_dir)
    save_path = os.path.join(
        class_dir,
        "nucleus_" +
        GENOTYPE +
        "_" +
        EXPERIMENT +
        "_" +
        str(tid) +
        "_" +
        cls +
        ".tif")

    t2 = time.time()
    IJ.saveAsTiff(imp, save_path)
    print("  saveAsTiff: %.1fs" % (time.time() - t2))

    imp.close()
    print("  Track %d total: %.1fs" % (tid, time.time() - t_track_start))
    print("  Saved: " + save_path)

IJ.showProgress(1, 1)
print("Done. Output: " + outDir)
if TEST_MODE:
    print("Check the MASK_track* windows - scroll through all 25 frames "
          "to verify nucleus fill.")
    print("Check MASK CHECK line - filled px should be 3000-6000 for a "
          "nucleus-sized region.")
    print("If everything looks correct, set TEST_MODE = False to run "
          "full batch.")
