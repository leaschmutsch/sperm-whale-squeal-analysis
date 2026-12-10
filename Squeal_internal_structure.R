
# ============================================================
# SPERM WHALE SQUEAL INTERNAL STRUCTURE
# Fine-scale waveform and inter-click interval visualization
# Figure layout inspired by Weir et al. (2007)
# ============================================================

library(tuneR)
library(signal)
library(seewave)
library(pracma)
library(ggplot2)

# ------------------------------------------------------------
# 1. USER SETTINGS
# ------------------------------------------------------------

wav_file <- file.choose()

# Temporal window within the selected WAV file
start_time <- 0.085
window_ms <- 10

# Waveform displayed: "raw" or "filtered"
waveform_type <- "raw"

# Click detection parameters
band <- c(500, 8000)
ici_min_ms <- 0.7
relative_threshold <- 1.1
threshold_window_ms <- 20

# Optional detection markers
show_detected_peaks <- FALSE

# Figure dimensions
figure_width <- 90
figure_height <- 75
resolution <- 600

# Output directory
output_dir <- file.path(
  dirname(wav_file),
  "internal_structure_figures"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ------------------------------------------------------------
# 2. READ AUDIO
# ------------------------------------------------------------

wav <- tuneR::readWave(wav_file)

fs <- wav@samp.rate
x <- as.numeric(wav@left)

if (fs != 48000) {
  stop("Expected a sampling rate of 48000 Hz.")
}

if (max(abs(x)) == 0) {
  stop("The selected audio file contains no signal.")
}

# Remove DC offset and normalize amplitude
x <- x - mean(x)
x <- x / max(abs(x))

time <- (seq_along(x) - 1) / fs

# ------------------------------------------------------------
# 3. BANDPASS FILTER
# ------------------------------------------------------------

bf <- signal::butter(
  3,
  band / (fs / 2),
  type = "pass"
)

xf <- signal::filtfilt(bf, x)

# ------------------------------------------------------------
# 4. CLICK DETECTION
# ------------------------------------------------------------

# Hilbert amplitude envelope
envelope <- as.numeric(
  seewave::env(
    xf,
    f = fs,
    envt = "hil",
    plot = FALSE
  )
)

# Local amplitude reference
window_samples <- round(
  threshold_window_ms * fs / 1000
)

local_level <- as.numeric(
  stats::filter(
    envelope,
    rep(1 / window_samples, window_samples),
    sides = 2
  )
)

# Replace missing values at the signal edges
valid <- which(is.finite(local_level))

if (length(valid) == 0) {
  stop("Audio is too short for the threshold window.")
}

local_level <- approx(
  x = valid,
  y = local_level[valid],
  xout = seq_along(local_level),
  rule = 2
)$y

local_level <- pmax(
  local_level,
  .Machine$double.eps
)

relative_envelope <- envelope / local_level

# Detect individual envelope peaks
peaks <- pracma::findpeaks(
  relative_envelope,
  minpeakheight = relative_threshold,
  minpeakdistance = round(ici_min_ms * fs / 1000)
)

if (is.null(peaks)) {
  stop("No peaks detected.")
}

peak_indices <- sort(as.integer(peaks[, 2]))
peak_times <- (peak_indices - 1) / fs

# ------------------------------------------------------------
# 5. SELECT FINE-SCALE WAVEFORM
# ------------------------------------------------------------

end_time <- start_time + window_ms / 1000

if (start_time < 0 || end_time > length(x) / fs) {
  stop("Selected window is outside the audio file.")
}

if (!waveform_type %in% c("raw", "filtered")) {
  stop("Invalid waveform type.")
}

display_signal <- if (waveform_type == "raw") x else xf

# Normalize the displayed signal
display_signal <- display_signal /
  max(abs(display_signal))

selected <- which(
  time >= start_time & time < end_time
)

waveform <- data.frame(
  time_ms = (time[selected] - start_time) * 1000,
  amplitude = display_signal[selected]
)

# Detected peaks within the selected window
selected_peaks <- peak_indices[
  peak_times >= start_time &
    peak_times < end_time
]

peak_data <- data.frame(
  time_ms = (time[selected_peaks] - start_time) * 1000,
  amplitude = display_signal[selected_peaks]
)

if (nrow(peak_data) < 2) {
  stop("Fewer than two peaks in the selected window.")
}

# ------------------------------------------------------------
# 6. SELECT AN INTER-CLICK INTERVAL
# ------------------------------------------------------------

# Choose two consecutive detections near the window centre
pair <- floor(nrow(peak_data) / 2)

ici_start <- peak_data$time_ms[pair]
ici_end <- peak_data$time_ms[pair + 1]

ici_ms <- ici_end - ici_start
click_rate <- 1000 / ici_ms

# Vertical position of the ICI annotation
amplitude_range <- diff(range(waveform$amplitude))

bar_y <- max(waveform$amplitude) +
  0.12 * amplitude_range

tick_height <- 0.035 * amplitude_range

# ------------------------------------------------------------
# 7. CREATE PUBLICATION FIGURE
# ------------------------------------------------------------

figure <- ggplot(
  waveform,
  aes(x = time_ms, y = amplitude)
) +
  
  geom_line(
    colour = "black",
    linewidth = 0.35
  ) +
  
  # Horizontal ICI bar
  annotate(
    "segment",
    x = ici_start,
    xend = ici_end,
    y = bar_y,
    yend = bar_y,
    linewidth = 0.6
  ) +
  
  # Left endpoint
  annotate(
    "segment",
    x = ici_start,
    xend = ici_start,
    y = bar_y,
    yend = bar_y - tick_height,
    linewidth = 0.6
  ) +
  
  # Right endpoint
  annotate(
    "segment",
    x = ici_end,
    xend = ici_end,
    y = bar_y,
    yend = bar_y - tick_height,
    linewidth = 0.6
  ) +
  
  # ICI label
  annotate(
    "text",
    x = (ici_start + ici_end) / 2,
    y = bar_y + 0.06 * amplitude_range,
    label = "ICI",
    fontface = "bold",
    size = 3.5
  ) +
  
  scale_x_continuous(
    breaks = seq(0, window_ms, by = 2),
    limits = c(0, window_ms),
    expand = c(0, 0)
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.12))
  ) +
  
  labs(
    x = "Time (ms)",
    y = "Normalized amplitude"
  ) +
  
  theme_classic(
    base_size = 10,
    base_family = "sans"
  ) +
  
  theme(
    axis.title = element_text(
      size = 10,
      colour = "black"
    ),
    axis.text = element_text(
      size = 9,
      colour = "black"
    ),
    axis.line = element_line(
      linewidth = 0.4
    ),
    axis.ticks = element_line(
      linewidth = 0.4
    ),
    plot.margin = margin(5, 5, 5, 5),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# Optional markers showing detected pulse positions
if (show_detected_peaks) {
  
  figure <- figure +
    
    geom_point(
      data = peak_data,
      aes(x = time_ms, y = amplitude),
      colour = "#D55E00",
      size = 1.5
    )
}

print(figure)

# ------------------------------------------------------------
# 8. EXPORT FIGURE
# ------------------------------------------------------------

file_prefix <- paste0(
  tools::file_path_sans_ext(basename(wav_file)),
  "_internal_structure_",
  waveform_type,
  "_",
  window_ms,
  "ms"
)

ggsave(
  file.path(output_dir, paste0(file_prefix, ".tiff")),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  dpi = resolution,
  compression = "lzw",
  bg = "white"
)

ggsave(
  file.path(output_dir, paste0(file_prefix, ".png")),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(output_dir, paste0(file_prefix, ".pdf")),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  bg = "white"
)

# ------------------------------------------------------------
# 9. EXPORT PROCESSING PARAMETERS
# ------------------------------------------------------------

parameters <- data.frame(
  audio_file = basename(wav_file),
  sampling_rate_hz = fs,
  audio_channel = 1,
  contour_type = "Convex",
  waveform_displayed = waveform_type,
  segment_start_s = start_time,
  segment_end_s = end_time,
  segment_duration_ms = window_ms,
  filter_lower_hz = band[1],
  filter_upper_hz = band[2],
  butterworth_order = 3,
  filter_application = "Forward-backward",
  envelope_method = "Hilbert",
  relative_threshold = relative_threshold,
  threshold_window_ms = threshold_window_ms,
  minimum_ici_ms = ici_min_ms,
  detected_peaks = nrow(peak_data),
  illustrated_ici_start_ms = ici_start,
  illustrated_ici_end_ms = ici_end,
  illustrated_ici_ms = ici_ms,
  illustrated_click_rate = click_rate,
  figure_width_mm = figure_width,
  figure_height_mm = figure_height,
  tiff_resolution_dpi = resolution
)

write.csv(
  parameters,
  file.path(
    output_dir,
    paste0(file_prefix, "_parameters.csv")
  ),
  row.names = FALSE
)

write.csv(
  peak_data,
  file.path(
    output_dir,
    paste0(file_prefix, "_detected_peaks.csv")
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    paste0(file_prefix, "_sessionInfo.txt")
  )
)

# ------------------------------------------------------------
# 10. DISPLAY RESULTS
# ------------------------------------------------------------

cat("\n====================================\n")
cat("SQUEAL INTERNAL STRUCTURE\n")
cat("====================================\n")
cat("Audio:", basename(wav_file), "\n")
cat("Waveform:", waveform_type, "\n")
cat("Segment start:", start_time, "s\n")
cat("Segment end:", end_time, "s\n")
cat("Detected peaks:", nrow(peak_data), "\n")
cat("Illustrated ICI:", round(ici_ms, 3), "ms\n")
cat("Click rate:", round(click_rate, 1), "clicks/s\n")
cat("Output directory:", output_dir, "\n")
cat("====================================\n")
