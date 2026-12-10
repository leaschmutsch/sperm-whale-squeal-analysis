
# ============================================================
# SPERM WHALE SQUEAL CONTOUR VISUALIZATION
# ============================================================
#
# Spectrograms illustrating six sperm
# whale squeal contour categories.
#
# Contour terminology follows Weir et al. (2007).
# Contour classifications and representative recordings
# are supplied by the researcher.
#
# Audio excerpts are manually selected in Raven.
#
# All spectrograms use identical acoustic processing
# parameters and a shared power spectral density scale.
#
# No filtering or peak amplitude normalization is applied.
#
# ============================================================


# 1. REQUIRED PACKAGES ---------------------------------------

library(tuneR)
library(ggplot2)
library(viridis)
library(cowplot)
library(scales)


# 2. INPUT AND OUTPUT DIRECTORIES ----------------------------

# Select any WAV file from the folder containing the six
# manually trimmed audio excerpts.

input_dir <- dirname(file.choose())

output_dir <- file.path(
  input_dir,
  "contour_figures"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# 3. SPECTROGRAM AND FIGURE PARAMETERS ------------------------

# Acoustic processing parameters

fft_size <- 512

overlap <- 0.875

max_freq <- 12

frequency_tick_interval <- 2

db_min <- -125
db_max <- -60

psd_tick_interval <- 10

colour_palette <- "D"
palette_name <- "viridis"

audio_channel <- 1


# Figure dimensions in millimetres

figure_width <- 188
figure_height <- 255

# Panel aspect ratio: height / width
# 1.0 = square spectrograms
# 0.9 = slightly rectangular spectrograms

panel_aspect_ratio <- 1.0

# FALSE preserves independent time axes.
# TRUE applies a common time axis to all panels.

common_time_axis <- FALSE


# Parameter validation

stopifnot(
  fft_size > 0,
  fft_size %% 2 == 0,
  overlap >= 0,
  overlap < 1,
  db_max > db_min,
  max_freq > 0,
  frequency_tick_interval > 0,
  psd_tick_interval > 0,
  panel_aspect_ratio > 0,
  audio_channel %in% c(1, 2)
)


# 4. CONTOUR CATEGORIES --------------------------------------

contour_types <- c(
  "Downsweep",
  "Upsweep",
  "Flat",
  "Concave",
  "Convex",
  "Variable"
)

panel_letters <- LETTERS[1:6]


# 5. IDENTIFY AUDIO FILES ------------------------------------

wav_files <- list.files(
  input_dir,
  pattern = "\\.wav$",
  full.names = TRUE,
  ignore.case = TRUE
)

get_contour_file <- function(contour) {
  
  matched <- wav_files[
    grepl(
      paste0("_", contour, "\\.wav$"),
      basename(wav_files),
      ignore.case = TRUE
    )
  ]
  
  if (length(matched) != 1) {
    
    stop(
      paste(
        "Expected exactly one WAV file for:",
        contour,
        "- found:",
        length(matched)
      )
    )
    
  }
  
  matched
  
}

selected_files <- vapply(
  contour_types,
  get_contour_file,
  character(1)
)

cat("\nSelected audio files:\n")

print(selected_files)


# 6. SPECTROGRAM FUNCTION ------------------------------------

calculate_spectrogram <- function(file) {
  
  wav <- tuneR::readWave(file)
  
  fs <- wav@samp.rate
  
  if (fs != 48000) {
    
    stop(
      "Unexpected sampling rate in: ",
      basename(file)
    )
    
  }
  
  
  # Extract the selected audio channel.
  
  if (wav@stereo && audio_channel == 2) {
    
    x <- as.numeric(wav@right)
    
  } else {
    
    x <- as.numeric(wav@left)
    
  }
  
  duration <- length(x) / fs
  
  
  # Convert PCM samples to digital full-scale units.
  # This is not peak amplitude normalization.
  
  if (wav@pcm) {
    
    if (wav@bit == 8) {
      
      x_fs <- (x - 128) / 128
      
    } else {
      
      x_fs <- x / 2^(wav@bit - 1)
      
    }
    
  } else {
    
    x_fs <- x
    
  }
  
  stopifnot(
    all(is.finite(x_fs)),
    length(x_fs) >= fft_size,
    max(abs(x_fs)) > 0,
    max_freq <= fs / 2000
  )
  
  
  # Hann analysis window.
  
  hann <- 0.5 - 0.5 * cos(
    2 * pi * (0:(fft_size - 1)) /
      (fft_size - 1)
  )
  
  hop_size <- round(
    fft_size * (1 - overlap)
  )
  
  stopifnot(hop_size > 0)
  
  frame_starts <- seq(
    from = 1,
    to = length(x_fs) - fft_size + 1,
    by = hop_size
  )
  
  
  # Calculate one-sided power spectral density.
  
  power_matrix <- vapply(
    
    frame_starts,
    
    function(i) {
      
      segment <- x_fs[
        i:(i + fft_size - 1)
      ]
      
      spectrum <- fft(
        segment * hann
      )
      
      power <- Mod(
        spectrum[1:(fft_size / 2 + 1)]
      )^2 / (fs * sum(hann^2))
      
      
      # One-sided PSD correction.
      # DC and Nyquist components are not doubled.
      
      power[2:(length(power) - 1)] <-
        2 * power[2:(length(power) - 1)]
      
      power
      
    },
    
    numeric(fft_size / 2 + 1)
    
  )
  
  
  # Time coordinates at analysis-window centres.
  
  spec_time <- (
    frame_starts - 1 +
      (fft_size - 1) / 2
  ) / fs
  
  
  # Frequency coordinates in kHz.
  
  spec_freq <- (
    0:(fft_size / 2)
  ) * fs / fft_size / 1000
  
  
  # PSD in dB relative to digital full scale per Hz.
  
  power_db <- 10 * log10(
    pmax(power_matrix, 1e-20)
  )
  
  
  # Convert the spectrogram matrix to long format.
  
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
  
  
  # Retain acoustic processing metadata.
  
  list(
    
    data = spectrogram,
    
    duration = duration,
    
    sampling_rate = fs,
    
    bit_depth = wav@bit,
    
    channels = ifelse(
      wav@stereo, 2, 1
    ),
    
    hop_size = hop_size,
    
    file = basename(file)
    
  )
  
}


# 7. PROCESS ALL RECORDINGS ----------------------------------

spectrograms <- lapply(
  selected_files,
  calculate_spectrogram
)

names(spectrograms) <- contour_types

max_duration <- max(
  
  vapply(
    
    spectrograms,
    
    function(x) x$duration,
    
    numeric(1)
    
  )
  
)

cat("\nAudio excerpt durations:\n")

print(
  
  vapply(
    
    spectrograms,
    
    function(x) x$duration,
    
    numeric(1)
    
  )
  
)


# 8. PUBLICATION THEME ---------------------------------------

theme_publication <- theme_classic(
  
  base_size = 9,
  
  base_family = "sans"
  
) +
  
  theme(
    
    # Square spectrogram panels.
    
    aspect.ratio = panel_aspect_ratio,
    
    axis.title = element_text(
      size = 9,
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 8,
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.35,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.35,
      colour = "black"
    ),
    
    axis.ticks.length = grid::unit(
      1.2, "mm"
    ),
    
    plot.title = element_text(
      size = 10,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 4)
    ),
    
    legend.title = element_text(
      size = 8
    ),
    
    legend.text = element_text(
      size = 8
    ),
    
    plot.margin = margin(
      4, 4, 4, 4
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    )
    
  )


# 9. CREATE INDIVIDUAL PANELS ---------------------------------

create_panel <- function(
    spec,
    contour,
    panel_letter,
    show_legend = FALSE
) {
  
  # Preserve the original duration of each excerpt.
  
  if (common_time_axis) {
    
    x_max <- max_duration
    
  } else {
    
    x_max <- spec$duration
    
  }
  
  
  # Adapt time tick spacing to excerpt duration.
  
  time_step <- if (x_max <= 0.5) {
    
    0.1
    
  } else if (x_max <= 1.5) {
    
    0.2
    
  } else {
    
    0.5
    
  }
  
  
  # Identical PSD scale for all contour categories.
  
  p <- ggplot(
    
    spec$data,
    
    aes(
      x = time,
      y = frequency,
      fill = power
    )
    
  ) +
    
    geom_raster(
      interpolate = FALSE
    ) +
    
    
    # Shared Viridis colour scale.
    
    scale_fill_viridis_c(
      
      option = colour_palette,
      
      limits = c(
        db_min,
        db_max
      ),
      
      breaks = seq(
        ceiling(db_min / psd_tick_interval) *
          psd_tick_interval,
        floor(db_max / psd_tick_interval) *
          psd_tick_interval,
        by = psd_tick_interval
      ),
      
      oob = scales::squish,
      
      name = "PSD\n(dB FS/Hz)"
      
    ) +
    
    
    # Time axis.
    
    scale_x_continuous(
      
      breaks = scales::breaks_width(
        time_step
      ),
      
      expand = c(0, 0)
      
    ) +
    
    
    # Frequency axis.
    
    scale_y_continuous(
      
      breaks = seq(
        0,
        max_freq,
        by = frequency_tick_interval
      ),
      
      expand = c(0, 0)
      
    ) +
    
    
    # Display limits only.
    # No filtering or modification of the audio data.
    
    coord_cartesian(
      
      xlim = c(0, x_max),
      
      ylim = c(0, max_freq),
      
      expand = FALSE
      
    ) +
    
    
    # Panel identification.
    
    annotate(
      
      "text",
      
      x = x_max * 0.025,
      
      y = max_freq * 0.975,
      
      label = panel_letter,
      
      colour = "white",
      
      fontface = "bold",
      
      size = 3.5,
      
      hjust = 0,
      
      vjust = 1
      
    ) +
    
    
    # Colour bar dimensions.
    
    guides(
      
      fill = guide_colourbar(
        
        barheight = grid::unit(
          85, "mm"
        ),
        
        barwidth = grid::unit(
          3.5, "mm"
        )
        
      )
      
    ) +
    
    labs(
      
      title = contour,
      
      x = NULL,
      
      y = NULL
      
    ) +
    
    theme_publication +
    
    theme(
      
      legend.position = if (
        show_legend
      ) {
        "right"
      } else {
        "none"
      }
      
    )
  
  p
  
}


# 10. GENERATE THE SIX SPECTROGRAMS ---------------------------

panels <- lapply(
  
  seq_along(contour_types),
  
  function(i) {
    
    create_panel(
      
      spec = spectrograms[[i]],
      
      contour = contour_types[i],
      
      panel_letter = panel_letters[i],
      
      show_legend = FALSE
      
    )
    
  }
  
)


# 11. EXTRACT A SINGLE SHARED COLOUR BAR ----------------------

# All panels use identical PSD limits and colour mapping.
# Therefore, one colour bar represents all six panels.

legend_plot <- create_panel(
  
  spec = spectrograms[[1]],
  
  contour = contour_types[1],
  
  panel_letter = panel_letters[1],
  
  show_legend = TRUE
  
)

shared_legend <- cowplot::get_legend(
  legend_plot
)

if (is.null(shared_legend)) {
  
  stop(
    "The shared colour bar could not be extracted."
  )
  
}


# 12. ASSEMBLE THE MULTIPANEL FIGURE --------------------------

# Arrange the six spectrograms in two columns and three rows.

panel_grid <- cowplot::plot_grid(
  
  plotlist = panels,
  
  ncol = 2,
  
  nrow = 3,
  
  align = "hv",
  
  axis = "tblr"
  
)


# Add a single shared frequency axis title.

frequency_label <- cowplot::ggdraw() +
  
  cowplot::draw_label(
    
    "Frequency (kHz)",
    
    angle = 90,
    
    size = 10,
    
    fontfamily = "sans"
    
  )


# Add a single shared time axis title.

time_label <- cowplot::ggdraw() +
  
  cowplot::draw_label(
    
    "Time (s)",
    
    size = 10,
    
    fontfamily = "sans"
    
  )


# Combine the shared frequency label and spectrograms.

main_grid <- cowplot::plot_grid(
  
  frequency_label,
  
  panel_grid,
  
  ncol = 2,
  
  rel_widths = c(
    0.045, 1
  )
  
)


# Add the shared time label below the panels.

main_grid <- cowplot::plot_grid(
  
  main_grid,
  
  time_label,
  
  ncol = 1,
  
  rel_heights = c(
    1, 0.035
  )
  
)


# Add the shared colour bar on the right.

figure <- cowplot::plot_grid(
  
  main_grid,
  
  shared_legend,
  
  ncol = 2,
  
  rel_widths = c(
    1, 0.13
  )
  
)

print(figure)


# 13. EXPORT FIGURE ------------------------------------------

file_prefix <- paste0(
  
  "Squeal_contours_FFT",
  
  fft_size,
  
  "_",
  
  max_freq,
  
  "kHz_",
  
  palette_name,
  
  "_AR",
  
  panel_aspect_ratio
  
)


# Publication-quality TIFF.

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


# PNG preview.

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


# PDF version.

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


# 14. EXPORT FIGURE PARAMETERS -------------------------------

figure_parameters <- do.call(
  
  rbind,
  
  lapply(
    
    seq_along(contour_types),
    
    function(i) {
      
      spec <- spectrograms[[i]]
      
      data.frame(
        
        panel = panel_letters[i],
        
        contour_type = contour_types[i],
        
        audio_file = spec$file,
        
        excerpt_duration_s = spec$duration,
        
        sampling_rate_hz = spec$sampling_rate,
        
        bit_depth = spec$bit_depth,
        
        audio_channels = spec$channels,
        
        selected_audio_channel = ifelse(
          spec$channels == 1,
          1,
          audio_channel
        ),
        
        fft_size = fft_size,
        
        window = "Hann",
        
        window_duration_ms =
          fft_size / spec$sampling_rate * 1000,
        
        overlap_percent = overlap * 100,
        
        effective_overlap_percent =
          (1 - spec$hop_size / fft_size) * 100,
        
        hop_size_samples = spec$hop_size,
        
        time_step_ms =
          spec$hop_size / spec$sampling_rate * 1000,
        
        frequency_bin_spacing_hz =
          spec$sampling_rate / fft_size,
        
        minimum_frequency_khz = 0,
        
        maximum_frequency_khz = max_freq,
        
        frequency_tick_interval_khz =
          frequency_tick_interval,
        
        psd_min_db = db_min,
        
        psd_max_db = db_max,
        
        dynamic_range_db = db_max - db_min,
        
        psd_tick_interval_db = psd_tick_interval,
        
        colour_palette = palette_name,
        
        psd_reference = "Digital full scale per Hz",
        
        filtering = "None",
        
        amplitude_normalization = "None",
        
        excerpt_selection =
          "Manual selection in Raven",
        
        display_start_s = 0,
        
        display_end_s = ifelse(
          common_time_axis,
          max_duration,
          spec$duration
        ),
        
        common_time_axis = common_time_axis,
        
        shared_colour_bar = TRUE,
        
        panel_aspect_ratio = panel_aspect_ratio,
        
        panel_columns = 2,
        
        panel_rows = 3,
        
        figure_width_mm = figure_width,
        
        figure_height_mm = figure_height,
        
        tiff_resolution_dpi = 600
        
      )
      
    }
    
  )
  
)

write.csv(
  
  figure_parameters,
  
  file.path(
    
    output_dir,
    
    paste0(
      file_prefix,
      "_parameters.csv"
    )
    
  ),
  
  row.names = FALSE
  
)


# 15. SAVE SESSION INFORMATION -------------------------------

writeLines(
  
  capture.output(sessionInfo()),
  
  file.path(
    
    output_dir,
    
    paste0(
      file_prefix,
      "_sessionInfo.txt"
    )
    
  )
  
)


# 16. SUMMARY ------------------------------------------------

cat("\n====================================\n")
cat("SQUEAL CONTOUR FIGURE COMPLETED\n")
cat("====================================\n")

cat(
  "Number of panels:",
  length(panels),
  "\n"
)

cat(
  "FFT size:",
  fft_size,
  "\n"
)

cat(
  "Overlap:",
  overlap * 100,
  "%\n"
)

cat(
  "Frequency range: 0-",
  max_freq,
  "kHz\n"
)

cat(
  "PSD limits:",
  db_min,
  "to",
  db_max,
  "dB FS/Hz\n"
)

cat(
  "Dynamic range:",
  db_max - db_min,
  "dB\n"
)

cat(
  "Colour palette:",
  palette_name,
  "\n"
)

cat(
  "Panel aspect ratio:",
  panel_aspect_ratio,
  "\n"
)

cat(
  "Shared colour bar: TRUE\n"
)

cat(
  "Figure dimensions:",
  figure_width,
  "x",
  figure_height,
  "mm\n"
)

print(
  
  figure_parameters[
    
    ,
    
    c(
      "panel",
      "contour_type",
      "audio_file",
      "excerpt_duration_s"
    )
    
  ]
  
)

cat(
  "\nOutput directory:\n",
  output_dir,
  "\n"
)
