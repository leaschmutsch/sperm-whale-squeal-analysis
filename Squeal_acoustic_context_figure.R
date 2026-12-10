
# ============================================================
# SPERM WHALE ACOUSTIC CONTEXT FIGURE
#
# Waveform, acoustic annotations and spectrogram
# ============================================================

library(tuneR)
library(ggplot2)
library(dplyr)
library(viridis)
library(patchwork)

# ------------------------------------------------------------
# 1. Input files and user-defined parameters
# ------------------------------------------------------------

# Select the exported WAV fragment
wav_file <- file.choose()

# Select the updated Raven selection table
annotation_file <- file.choose()

encounter <- "E422"

# Start time of the fragment in the original recording (s)
# IMPORTANT: enter the exact Raven Begin Time
start_time <- 715.3120

# Channel in the original Raven selection table
raven_channel <- 2

# Spectrogram parameters
fft_size <- 512
overlap <- 0.875
max_freq <- 20

# Fixed PSD display limits (dB FS/Hz)
db_min <- -125
db_max <- -60
dynamic_range <- db_max - db_min

# Spectrogram colour palette
colour_palette <- "D"
palette_name <- "viridis"

# Figure dimensions (mm)
figure_width <- 188
figure_height <- 115

# Output directory
output_dir <- "acoustic_figures"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ------------------------------------------------------------
# 2. Read audio
# ------------------------------------------------------------

wav <- readWave(wav_file)

fs <- wav@samp.rate

# Mono excerpts must correspond to the annotated channel
if (wav@stereo) {
  x <- if (raven_channel == 2) wav@right else wav@left
} else {
  x <- wav@left
}

x <- as.numeric(x)

duration <- length(x) / fs
end_time <- start_time + duration

# Convert PCM samples to full-scale units
if (wav@pcm) {
  
  if (wav@bit == 8) {
    x_fs <- (x - 128) / 128
  } else {
    x_fs <- x / (2^(wav@bit - 1))
  }
  
} else {
  
  x_fs <- x
  
}

# Normalize waveform for visualization only
stopifnot(
  all(is.finite(x_fs)),
  max(abs(x_fs)) > 0
)

x_norm <- x_fs / max(abs(x_fs))

waveform <- data.frame(
  time = (seq_along(x_norm) - 1) / fs,
  amplitude = x_norm
)

# Audio information
cat("\n--- Audio information ---\n")
cat("Encounter:", encounter, "\n")
cat("Sampling rate:", fs, "Hz\n")
cat("Bit depth:", wav@bit, "\n")
cat("Fragment duration:", duration, "s\n")
cat("Original start:", start_time, "s\n")
cat("Original end:", end_time, "s\n")

# ------------------------------------------------------------
# 3. Read and synchronize Raven annotations
# ------------------------------------------------------------

annotations <- read.delim(
  annotation_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Validate required columns
required_columns <- c(
  "Selection",
  "View",
  "Channel",
  "Begin Time (s)",
  "End Time (s)",
  "Annotation"
)

stopifnot(
  all(required_columns %in% names(annotations))
)

# Remove duplicated waveform selections and retain
# annotations overlapping the selected audio fragment

annotations <- annotations %>%
  filter(
    grepl("Spectrogram", View),
    Channel == raven_channel
  ) %>%
  mutate(
    Annotation = toupper(trimws(Annotation)),
    begin = `Begin Time (s)`,
    end = `End Time (s)`
  ) %>%
  distinct(Selection, .keep_all = TRUE) %>%
  filter(
    is.finite(begin),
    is.finite(end),
    end > begin,
    begin < end_time,
    end > start_time,
    Annotation %in% c(
      "SQ", "CH", "CO", "RC", "FC", "UN"
    )
  ) %>%
  mutate(
    xmin = pmax(begin - start_time, 0),
    xmax = pmin(end - start_time, duration),
    original_duration_s = end - begin,
    displayed_duration_s = xmax - xmin,
    clipped_at_start = begin < start_time,
    clipped_at_end = end > end_time
  ) %>%
  arrange(xmin)

# Check whether annotations were found
if (nrow(annotations) == 0) {
  stop(
    "No annotations found. Check start time and channel."
  )
}

cat("\n--- Acoustic annotations ---\n")
print(table(annotations$Annotation))

# ------------------------------------------------------------
# 4. Acoustic categories and colour palette
# ------------------------------------------------------------

signal_colours <- c(
  SQ = "#E69F00",
  CH = "#009E73",
  CO = "#0072B2",
  RC = "#808080",
  FC = "#CC79A7",
  UN = "#999933"
)

signal_labels <- c(
  SQ = "Squeals",
  CH = "Chirrups",
  CO = "Codas",
  RC = "Regular clicks",
  FC = "Fast clicks",
  UN = "Uncertain signals"
)

annotations$Annotation <- factor(
  annotations$Annotation,
  levels = rev(names(signal_colours))
)

# ------------------------------------------------------------
# 5. Calculate spectrogram
# ------------------------------------------------------------

hop_size <- round(fft_size * (1 - overlap))

stopifnot(
  hop_size > 0,
  fft_size %% 2 == 0,
  length(x_fs) >= fft_size,
  db_max > db_min
)

# Hann window
hann <- 0.5 - 0.5 * cos(
  2 * pi * (0:(fft_size - 1)) / (fft_size - 1)
)

# Frame starting positions
frame_starts <- seq(
  1,
  length(x_fs) - fft_size + 1,
  by = hop_size
)

# Calculate one-sided power spectral density
power_matrix <- vapply(
  frame_starts,
  function(i) {
    
    segment <- x_fs[i:(i + fft_size - 1)]
    
    spectrum <- fft(segment * hann)
    
    power <- Mod(
      spectrum[1:(fft_size / 2 + 1)]
    )^2 / (fs * sum(hann^2))
    
    # One-sided PSD correction
    # Exclude DC and Nyquist frequency bins
    power[2:(length(power) - 1)] <-
      2 * power[2:(length(power) - 1)]
    
    power
  },
  numeric(fft_size / 2 + 1)
)

# Time coordinates at the centre of each FFT window
spec_time <- (
  frame_starts - 1 + (fft_size - 1) / 2
) / fs

# Frequency coordinates (kHz)
spec_freq <- (
  0:(fft_size / 2)
) * fs / fft_size / 1000

# Convert PSD to decibels relative to full scale
power_db <- 10 * log10(
  pmax(power_matrix, 1e-20)
)

# Convert spectrogram matrix to long format
spectrogram <- data.frame(
  time = rep(
    spec_time,
    each = length(spec_freq)
  ),
  frequency = rep(
    spec_freq,
    times = length(spec_time)
  ),
  power = as.vector(power_db)
)

# Limit displayed frequencies without filtering the audio
max_freq <- min(max_freq, fs / 2000)

# Spectrogram information
cat("\n--- Spectrogram parameters ---\n")
cat("FFT size:", fft_size, "samples\n")
cat("Window: Hann\n")
cat("Overlap:", overlap * 100, "%\n")
cat("Window duration:", fft_size / fs * 1000, "ms\n")
cat("Frequency bin spacing:", fs / fft_size, "Hz\n")
cat("Time step:", hop_size / fs * 1000, "ms\n")
cat("Maximum frequency:", max_freq, "kHz\n")
cat("PSD minimum:", db_min, "dB FS/Hz\n")
cat("PSD maximum:", db_max, "dB FS/Hz\n")
cat("Dynamic range:", dynamic_range, "dB\n")

# ------------------------------------------------------------
# 6. Common publication theme
# ------------------------------------------------------------

theme_publication <- theme_classic(
  base_size = 10,
  base_family = "sans"
) +
  theme(
    axis.title = element_text(
      colour = "black",
      size = 10
    ),
    axis.text = element_text(
      colour = "black",
      size = 9
    ),
    axis.line = element_line(
      linewidth = 0.4,
      colour = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.4
    ),
    axis.ticks.length = grid::unit(1.5, "mm"),
    
    # Colour scale
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    
    # Figure spacing
    plot.margin = margin(5, 5, 5, 8),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# Shared time axis
time_breaks <- seq(
  0,
  duration,
  by = 1
)

# ------------------------------------------------------------
# 7. Acoustic annotation panel
# ------------------------------------------------------------

p_annotations <- ggplot(annotations) +
  geom_segment(
    aes(
      x = xmin,
      xend = xmax,
      y = Annotation,
      yend = Annotation,
      colour = Annotation
    ),
    linewidth = 2,
    lineend = "butt"
  ) +
  scale_colour_manual(
    values = signal_colours,
    guide = "none"
  ) +
  scale_y_discrete(
    labels = signal_labels,
    drop = TRUE,
    expand = expansion(add = 0.6)
  ) +
  scale_x_continuous(
    limits = c(0, duration),
    expand = c(0, 0),
    breaks = time_breaks
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_publication +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(
      size = 9,
      margin = margin(r = 4)
    )
  )

# ------------------------------------------------------------
# 8. Waveform panel
# ------------------------------------------------------------

p_waveform <- ggplot(
  waveform,
  aes(
    x = time,
    y = amplitude
  )
) +
  geom_line(
    linewidth = 0.15,
    colour = "black"
  ) +
  
  # Panel A: internal label
  annotate(
    "text",
    x = duration * 0.015,
    y = 0.98,
    label = "A",
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 3.5,
    colour = "black"
  ) +
  
  scale_x_continuous(
    limits = c(0, duration),
    expand = c(0, 0),
    breaks = time_breaks
  ) +
  scale_y_continuous(
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    expand = expansion(mult = 0.03)
  ) +
  labs(
    x = NULL,
    y = "Normalized amplitude"
  ) +
  theme_publication +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(
      margin = margin(r = 8)
    )
  )

# ------------------------------------------------------------
# 9. Spectrogram panel
# ------------------------------------------------------------

p_spectrogram <- ggplot(
  spectrogram,
  aes(
    x = time,
    y = frequency,
    fill = power
  )
) +
  geom_raster(
    interpolate = FALSE
  ) +
  
  # Panel B: internal label
  annotate(
    "text",
    x = duration * 0.015,
    y = max_freq * 0.98,
    label = "B",
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 3.5,
    colour = "white"
  ) +
  
  scale_fill_viridis_c(
    option = colour_palette,
    limits = c(db_min, db_max),
    breaks = seq(
      ceiling(db_min / 10) * 10,
      floor(db_max / 10) * 10,
      by = 10
    ),
    oob = scales::squish,
    name = "PSD\n(dB FS/Hz)"
  ) +
  scale_x_continuous(
    breaks = time_breaks,
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, max_freq, by = 4),
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = c(0, duration),
    ylim = c(0, max_freq),
    expand = FALSE
  ) +
  guides(
    fill = guide_colourbar(
      barheight = grid::unit(35, "mm"),
      barwidth = grid::unit(3.5, "mm")
    )
  ) +
  labs(
    x = "Time (s)",
    y = "Frequency (kHz)"
  ) +
  theme_publication +
  theme(
    axis.title.y = element_text(
      margin = margin(r = 8)
    )
  )

# ------------------------------------------------------------
# 10. Combine panels
# ------------------------------------------------------------

figure <- (
  p_annotations /
    p_waveform /
    p_spectrogram
) +
  plot_layout(
    heights = c(0.85, 1.3, 2.8)
  ) &
  theme(
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# Display figure
print(figure)

# ------------------------------------------------------------
# 11. Export publication-quality figures
# ------------------------------------------------------------

file_prefix <- paste0(
  encounter,
  "_acoustic_context_",
  sprintf("%.4f", start_time),
  "s_FFT",
  fft_size,
  "_",
  palette_name
)

# TIFF: publication-quality raster figure
ggsave(
  filename = file.path(
    output_dir,
    paste0(file_prefix, ".tiff")
  ),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# PNG: high-resolution preview
ggsave(
  filename = file.path(
    output_dir,
    paste0(file_prefix, ".png")
  ),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  dpi = 300,
  bg = "white"
)

# PDF: vector text, axes and annotations
ggsave(
  filename = file.path(
    output_dir,
    paste0(file_prefix, ".pdf")
  ),
  plot = figure,
  width = figure_width,
  height = figure_height,
  units = "mm",
  bg = "white"
)

# ------------------------------------------------------------
# 12. Export synchronized annotations
# ------------------------------------------------------------

write.csv(
  annotations,
  file.path(
    output_dir,
    paste0(file_prefix, "_annotations.csv")
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Export figure parameters for reproducibility
# ------------------------------------------------------------

figure_parameters <- data.frame(
  encounter = encounter,
  audio_file = basename(wav_file),
  annotation_file = basename(annotation_file),
  raven_channel = raven_channel,
  audio_channels = ifelse(wav@stereo, 2, 1),
  original_start_s = start_time,
  original_end_s = end_time,
  duration_s = duration,
  sampling_rate_hz = fs,
  bit_depth = wav@bit,
  fft_size = fft_size,
  window = "Hann",
  window_duration_ms = fft_size / fs * 1000,
  overlap_percent = overlap * 100,
  hop_size_samples = hop_size,
  time_step_ms = hop_size / fs * 1000,
  frequency_bin_spacing_hz = fs / fft_size,
  maximum_frequency_khz = max_freq,
  dynamic_range_db = dynamic_range,
  psd_min_db = db_min,
  psd_max_db = db_max,
  colour_palette = palette_name,
  filtering = "None",
  waveform_normalization = "Peak amplitude",
  figure_width_mm = figure_width,
  figure_height_mm = figure_height,
  tiff_resolution_dpi = 600
)

write.csv(
  figure_parameters,
  file.path(
    output_dir,
    paste0(file_prefix, "_parameters.csv")
  ),
  row.names = FALSE
)

# Save R session information
writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_dir,
    paste0(file_prefix, "_sessionInfo.txt")
  )
)

cat("\n--- Export completed ---\n")
cat(
  "Figures saved in:",
  normalizePath(output_dir),
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
