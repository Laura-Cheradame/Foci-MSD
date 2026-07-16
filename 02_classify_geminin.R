# ==================================================================================================
# Title: 02_classify_geminin.R
#
# Purpose: Classify nuclei as G1 vs S/G2 using a two-component Gaussian mixture model (GMM) on
#   per-nucleus mean geminin intensity, then select only nuclei that maintain the same class
#   across frames. TrackID is assigned by TrackMate's LAP tracker and is consistent across
#   frames, so nucleus identity is already solved - no linking step needed here.
#
# Input: trackmate_nuclei.csv (from 01_trackmate_cellpose.py)
#   columns: TrackID, Frame, X, Y, Area, H2B_Mean, Geminin_Mean
#
# Output: nuclei_classified.csv (all nuclei, with class label)
#         nuclei_stable.csv (stable-class nuclei only)
#         plots/geminin_gmm_tXX.pdf (one QC plot per frame)
#         plots/track_length_distribution.pdf
#         plots/class_composition_over_time.pdf
#   (all written next to the input CSV)
#
# Requirements: Must be run in RStudio (uses rstudioapi for interactive file selection).
#   Requires the following packages: tidyverse, mclust, fs, rstudioapi. Each is auto-installed
#   below if missing, or install manually in advance with:
#     install.packages(c("tidyverse", "mclust", "fs", "rstudioapi"))
#
# Next step: 03_crop_for_registration.py - pass nuclei_stable.csv as the nucleus list.
#
# Author: Laura - Date: 2026-07-15
# ==================================================================================================

# ---- 1. Setup Environment ----

## ---- 1.1 Load Packages ----
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
library(tidyverse)
if (!requireNamespace("mclust", quietly = TRUE)) install.packages("mclust")
library(mclust)
if (!requireNamespace("fs", quietly = TRUE)) install.packages("fs")
library(fs)

## ---- 1.2 Confirm RStudio ----
# This script relies on rstudioapi for interactive file selection and must be run from within
#   RStudio.
if (!requireNamespace("rstudioapi", quietly = TRUE)) install.packages("rstudioapi")
if (!rstudioapi::isAvailable()) {
  stop("This script must be run inside RStudio (uses rstudioapi for file/folder selection).")
}

## ---- 1.3 Set Parameters ----
MIN_FRAMES    <- 25    # minimum frames a track must span to count as "stable"
MAX_AMBIGUOUS <- 2     # maximum ambiguous frames allowed per track

# Ambiguous zone: nuclei whose posterior probability of being in the HIGHER component is
#   between LOW_CUTOFF and HIGH_CUTOFF are flagged as "ambiguous" rather than forced into G1 or
#   S/G2. These are excluded from the stable-nucleus filter.
LOW_CUTOFF  <- 0.15   # below this  -> G1
HIGH_CUTOFF <- 0.85   # above this  -> S/G2
                      # between     -> ambiguous (excluded)

## ---- 1.4 Set Paths ----
input_csv <- rstudioapi::selectFile(caption = "Select trackmate_nuclei.csv",
                                    filter = "CSV Files (*.csv)")
if (is.null(input_csv) || is.na(input_csv)) {
  stop("No file selected - please re-run and choose trackmate_nuclei.csv.")
}

output_dir <- path_dir(input_csv)
plot_dir   <- path(output_dir, "plots")
dir_create(plot_dir)

## ---- 1.5 Load Data ----
nuclei_raw <- read_csv(input_csv, show_col_types = FALSE)

message("Loaded ", nrow(nuclei_raw), " nucleus-frame entries from ", path_file(input_csv))
message("Frames: ", min(nuclei_raw$Frame), "-", max(nuclei_raw$Frame))
message("Unique tracks: ", length(unique(nuclei_raw$TrackID)))


# ---- 2. GMM Classification Per Frame ----

## ---- 2.1 Helper Function to Classify One Frame ----
# We fit a separate GMM at each frame rather than pooling all frames. This accounts for
#   gradual changes in geminin level across the timelapse (photobleaching, population shifts).
classify_frame <- function(df_frame, group_keys) {
  t <- group_keys$Frame   # passed by group_modify as .y
  g <- df_frame$Geminin_Mean

  # Log-transform to make the mixture more Gaussian. Add small offset to handle zero or
  #   near-zero values.
  g_log <- log1p(g)

  # Fit 2-component GMM (G = 2 enforced; modelNames = "V" allows unequal variances, which is
  #   typical for G1 vs S/G2).
  fit <- tryCatch(
    Mclust(g_log, G = 2, modelNames = "V", verbose = FALSE),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    warning("GMM failed at frame ", t, " - falling back to k-means")
    km <- kmeans(g_log, centers = 2, nstart = 20)
    # Assign: cluster with lower mean = G1
    low_cluster <- which.min(km$centers)
    df_frame$Class <- ifelse(km$cluster == low_cluster, "G1", "S_G2")
    df_frame$Prob_SG2 <- ifelse(km$cluster == low_cluster, 0, 1)
    df_frame$Ambiguous <- FALSE
    return(df_frame)
  }

  # Identify which component is "high geminin" (S/G2) by comparing component means on the
  #   log scale.
  high_comp <- which.max(fit$parameters$mean)
  low_comp <- which.min(fit$parameters$mean)

  # Posterior probability of belonging to the high component
  prob_high <- fit$z[, high_comp]

  df_frame$Prob_SG2 <- prob_high
  df_frame$Ambiguous <- prob_high > LOW_CUTOFF & prob_high < HIGH_CUTOFF
  df_frame$Class <- case_when(
    df_frame$Ambiguous       ~ "ambiguous",
    prob_high >= HIGH_CUTOFF ~ "S_G2",
    TRUE                     ~ "G1"
  )

  ### ---- 2.1.1 QC Plot for This Frame ----
  g_range <- seq(min(g_log) - 0.2, max(g_log) + 0.2, length.out = 300)
  dens_g1 <- fit$parameters$pro[low_comp] *
    dnorm(g_range,
          mean = fit$parameters$mean[low_comp],
          sd   = sqrt(fit$parameters$variance$sigmasq[low_comp]))
  dens_sg2 <- fit$parameters$pro[high_comp] *
    dnorm(g_range,
          mean = fit$parameters$mean[high_comp],
          sd   = sqrt(fit$parameters$variance$sigmasq[high_comp]))

  df_dens <- data.frame(
    log_gem = g_range,
    G1      = dens_g1,
    S_G2    = dens_sg2
  ) %>% pivot_longer(-log_gem, names_to = "Component", values_to = "Density")

  threshold_low <- fit$parameters$mean[low_comp] +
    2 * sqrt(fit$parameters$variance$sigmasq[low_comp])
  threshold_high <- fit$parameters$mean[high_comp] -
    2 * sqrt(fit$parameters$variance$sigmasq[high_comp])

  p <- ggplot() +
    geom_histogram(
      data = data.frame(log_gem = g_log, Class = df_frame$Class),
      aes(x = log_gem, fill = Class, y = after_stat(density)),
      bins = 30, alpha = 0.45, position = "identity"
    ) +
    geom_line(
      data = df_dens,
      aes(x = log_gem, y = Density, colour = Component),
      linewidth = 1.1
    ) +
    annotate("rect",
      xmin = threshold_low, xmax = threshold_high,
      ymin = -Inf, ymax = Inf,
      alpha = 0.08, fill = "grey40"
    ) +
    annotate("text",
      x = mean(c(threshold_low, threshold_high)),
      y = Inf, vjust = 1.5, size = 3, colour = "grey40",
      label = "ambiguous zone"
    ) +
    scale_fill_manual(
      values = c(G1 = "#4E79A7", S_G2 = "#F28E2B", ambiguous = "grey70")
    ) +
    scale_colour_manual(
      values = c(G1 = "#4E79A7", S_G2 = "#F28E2B")
    ) +
    labs(
      title = paste0("Frame ", t, " - geminin GMM classification"),
      subtitle = paste0(
        "G1 n=", sum(df_frame$Class == "G1"), "  |  ",
        "S/G2 n=", sum(df_frame$Class == "S_G2"), "  |  ",
        "ambiguous n=", sum(df_frame$Class == "ambiguous")
      ),
      x = "log(Geminin mean + 1)",
      y = "Density"
    ) +
    theme_classic(base_size = 11)

  ggsave(
    filename = path(plot_dir, sprintf("geminin_gmm_t%02d.pdf", t)),
    plot     = p,
    width    = 6, height = 4
  )

  df_frame
}

## ---- 2.2 Apply Classification to Each Frame ----
classified <- nuclei_raw %>%
  group_by(Frame) %>%
  group_modify(~ classify_frame(.x, .y)) %>%
  ungroup()

message("Classification complete")
message("  G1        : ", sum(classified$Class == "G1"))
message("  S/G2      : ", sum(classified$Class == "S_G2"))
message("  Ambiguous : ", sum(classified$Class == "ambiguous"))


# ---- 3. Stable-Class Selection ----

## ---- 3.1 QC: Track Length Distribution ----
track_lengths <- classified %>%
  count(TrackID, name = "n_frames_detected")

p_tracks <- ggplot(track_lengths, aes(x = n_frames_detected)) +
  geom_histogram(binwidth = 1, fill = "#59A14F", colour = "white") +
  geom_vline(xintercept = MIN_FRAMES, linetype = "dashed",
             colour = "firebrick", linewidth = 0.8) +
  annotate("text", x = MIN_FRAMES, y = Inf, vjust = 1.5,
           hjust = 1.1, colour = "firebrick", size = 3,
           label = paste0("Min required (", MIN_FRAMES, " frames)")) +
  labs(title = "Track length distribution (from TrackMate)",
       subtitle = paste0("Tracks spanning >= ", MIN_FRAMES, " frames: ",
                         sum(track_lengths$n_frames_detected >= MIN_FRAMES)),
       x = "Number of frames detected", y = "Number of tracks") +
  theme_classic(base_size = 11)

ggsave(path(plot_dir, "track_length_distribution.pdf"),
       p_tracks, width = 6, height = 4)

message("QC plot: plots/track_length_distribution.pdf")
message("  If few tracks span the minimum frames, increase LINKING_MAX_DIST or ",
        "MAX_GAP_FRAMES in the Jython script.")

## ---- 3.2 Stability Filter ----
# Keep tracks that:
#   - span at least MIN_FRAMES frames
#   - have at most MAX_AMBIGUOUS ambiguous frames
#   - have exactly one non-ambiguous class (no switching)
stable_tracks <- classified %>%
  filter(!is.na(TrackID)) %>%
  group_by(TrackID) %>%
  summarise(
    n_frames = n(),
    n_ambiguous = sum(Class == "ambiguous"),
    n_classes = n_distinct(Class[Class != "ambiguous"]),
    dominant_class = {
      cls <- Class[Class != "ambiguous"]
      if (length(cls) == 0) NA_character_
      else names(sort(table(cls), decreasing = TRUE))[1]
    },
    .groups = "drop"
  ) %>%
  filter(
    n_frames >= MIN_FRAMES,        # at least MIN_FRAMES frames
    n_ambiguous <= MAX_AMBIGUOUS,  # at most MAX_AMBIGUOUS ambiguous frames
    n_classes == 1                 # never switches class
  )

message("Stable nuclei found: ", nrow(stable_tracks))
message("  Stable G1   : ", sum(stable_tracks$dominant_class == "G1"))
message("  Stable S/G2 : ", sum(stable_tracks$dominant_class == "S_G2"))

# Extract full records for stable nuclei
stable_dat <- classified %>%
  filter(TrackID %in% stable_tracks$TrackID) %>%
  left_join(select(stable_tracks, TrackID, dominant_class), by = "TrackID") %>%
  arrange(TrackID, Frame)


# ---- 4. Summary QC Plot: Class Composition Over Time ----
class_over_time <- classified %>%
  count(Frame, Class) %>%
  group_by(Frame) %>%
  mutate(Pct = n / sum(n) * 100)

p_summary <- ggplot(class_over_time, aes(x = Frame, y = Pct, fill = Class)) +
  geom_area(alpha = 0.75, position = "stack") +
  scale_fill_manual(
    values = c(G1 = "#4E79A7", S_G2 = "#F28E2B", ambiguous = "grey70")
  ) +
  labs(
    title = "Cell cycle composition across timelapse",
    subtitle = paste0("Stable nuclei: ", nrow(stable_tracks),
                      "  (G1=", sum(stable_tracks$dominant_class == "G1"),
                      ", S/G2=", sum(stable_tracks$dominant_class == "S_G2"), ")",
                      "  |  min ", MIN_FRAMES, " frames, max ",
                      MAX_AMBIGUOUS, " ambiguous"),
    x = "Frame", y = "% of nuclei"
  ) +
  theme_classic(base_size = 12)

ggsave(
  filename = path(plot_dir, "class_composition_over_time.pdf"),
  plot     = p_summary,
  width    = 8, height = 4
)

message("Summary QC plot: plots/class_composition_over_time.pdf")


# ---- 5. Export Results ----
# NOTE: write_csv() (not write_excel_csv()) is used deliberately here - write_excel_csv() adds
#   a UTF-8 BOM for Excel compatibility, but nuclei_stable.csv is read back downstream by
#   03_crop_for_registration.py using Python's csv.DictReader, which does not strip a BOM and
#   would corrupt the first column name (TrackID). Everywhere else in this pipeline, csv output
#   consumed only by humans/Excel uses write_excel_csv(); output consumed by another pipeline
#   script uses write_csv().
write_csv(classified, path(output_dir, "nuclei_classified.csv"))
write_csv(stable_dat, path(output_dir, "nuclei_stable.csv"))

message("Written:")
message("  nuclei_classified.csv  (all frames, all nuclei)")
message("  nuclei_stable.csv      (stable-class nuclei only)")
message("  plots/geminin_gmm_tXX.pdf  (one QC plot per frame)")
message("\nNext step: run 03_crop_for_registration.py")
message("  Pass nuclei_stable.csv as the nucleus list.")
