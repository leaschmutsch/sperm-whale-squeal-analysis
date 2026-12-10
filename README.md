# Sperm whale squeals — ICI and click repetition rate analysis

This repository provides a custom R implementation for the analysis of inter-click intervals (ICIs) and click repetition rates in sperm whale (*Physeter macrocephalus*) squeals.

The analytical approach was informed by the methodology described in Weir et al. (2007), including the use of 10-ms analysis segments. The code was developed independently with AI-assisted programming (Claude), without reusing or modifying any source code from Weir et al. (2007).

The implementation includes automated pulse detection, signal processing, segment-based temporal analysis, autocorrelation and threshold sensitivity analysis. Manual count validation (Sections 3 and 4) is retained as an optional procedure for future analyses and has not been performed for the analysis documented here.

## Setup — install packages and prepare the working directory

Open RStudio and install the required packages (first use only):

```r
install.packages(c("tuneR", "signal", "seewave", "pracma"))
setwd("path/to/analysis_folder")
```

Save `squeal_ICI_analysis.R` and the input WAV files in this folder. Open the script in RStudio. Run the sections indicated below using Run (Cmd+Enter on macOS or Ctrl+Enter on Windows/Linux).

## STEP 1: SELECT AND EXPORT SQUEAL EXCERPTS IN RAVEN

Manually select acoustically clean sections of squeals by inspecting spectrograms in Raven. Avoid temporal overlap with clicks or chirrups. Export each excerpt as a separate WAV file. The reference dataset contains ten excerpts sampled at 48 kHz. The script reads the left channel (or the only channel for mono recordings).

## STEP 2: LOAD PACKAGES AND ANALYSIS FUNCTIONS

Run Section 1 of `squeal_ICI_analysis.R` to load the packages and define the analysis functions.

```r
library(tuneR)
library(signal)
library(seewave)
library(pracma)
```

The library commands alone do not define the functions; execute the entire section.

## STEP 3: DEFINE INPUT FILES

Run Section 2 of the script after editing its `files` vector to match your WAV filenames. Alternatively, to analyse every WAV in a folder containing only selected squeal excerpts, replace the vector with:

```r
files <- list.files(pattern = "[.]wav$", ignore.case = TRUE)
stopifnot(length(files) > 0, all(file.exists(files)))
```

## STEP 4: RUN THE STANDARD ICI ANALYSIS

In Section 5, set the detection parameters and run the entire section:

```r
THRESHOLD <- 1.1
ICI_MIN_MS <- 0.7
```

Alternatively, after checking the file list and settings, run the complete script (Sections 3 and 4 define optional functions but do not invoke them):

```r
source("squeal_ICI_analysis.R")
```

The analysis centres and normalises the waveform, applies a forward–backward Butterworth band-pass filter, extracts the Hilbert envelope, normalises it by its local moving mean and detects peaks. Consecutive peaks define ICIs; only intervals with both peaks in the same complete 10-ms segment are retained. Segment means and repetition rates are calculated for segments with at least five ICIs. Autocorrelation and threshold sensitivity are computed automatically.

### Default analysis settings


| Parameter | Value |
|---|---|
| Butterworth filter order (per pass) | 3 |
| Band-pass frequency range | 500–8000 Hz |
| Filtering | Forward–backward |
| Amplitude envelope | Hilbert transform |
| Local moving mean | 20 ms |
| Relative detection threshold | 1.1 |
| Minimum peak separation | 0.7 ms |
| Complete, non-overlapping segments | 10 ms |
| Minimum ICIs per segment | 5 |
| Autocorrelation lag range | 0.5–2.5 ms |
| Threshold sensitivity range | 0.9–1.3, step 0.1 |
| Stability criterion | Relative variability < 10% |

## STEP 5: INSPECT AND EXPORT RESULTS

```r
results <- read.csv2("ICI_results.csv")
View(results)
```

Inspect the diagnostic PNGs and verify that all expected files are represented. Failed files are reported in the console and omitted. Back up outputs before repeating the analysis because the standard CSV and PNG files are overwritten.

## STEP 6 (OPTIONAL): GENERATE MANUAL COUNT WINDOWS

Run the function definition in Section 3, then execute:

```r
manual_windows(files, n_windows = 3, width = 0.02, seed = 42)
```

Count pulses in each `window_XX_Y.png` without viewing automated detections. Enter counts in `n_manual` in `manual_counts.csv`, preserving its semicolon delimiter and decimal precision. Back up or rename the CSV before generating new windows.

## STEP 7 (OPTIONAL): VALIDATE THE DETECTION THRESHOLD

Run the function definition in Section 4, then execute:

```r
val <- validate_threshold(csv = "manual_counts.csv",
                          thresholds = seq(0.7, 1.4, 0.1))
val$summary
val$threshold
```

The function selects the threshold with the lowest mean absolute count error in the calibration group and reports performance in the test group. Groups are assigned by file. Relative error is undefined for zero manual counts. The default minimum separation is 0.7 ms. To use the selected threshold, explicitly update `THRESHOLD` in Section 5 and rerun that section. These optional manual validation procedures were not performed for the reference analysis.

## STEP 8 (OPTIONAL): COMPARE MINIMUM PEAK SEPARATIONS


After running Sections 1 and 2, compare minimum peak separations without generating diagnostic figures:

```r
comparison <- do.call(rbind, lapply(files, function(f) {
  do.call(rbind, lapply(c(0.5, 0.7), function(m) {
    r <- analyse_squeal(f, ici_min_ms = m, relative_threshold = 1.1,
                        save_png = FALSE)
    r$minimum_separation_ms <- m
    r
  }))
}))
write.csv2(comparison, "separation_comparison.csv", row.names = FALSE)
```

## Output files and column definitions


`ICI_results.csv` (semicolon delimiter, decimal comma):

| Column | Interpretation |
|---|---|
| `file`, `fs`, `dur_s` | WAV filename, sampling frequency (Hz), excerpt duration (s) |
| `n_clicks` | Peaks detected across the entire excerpt |
| `n_seg` | Valid segments |
| `mean_ici_ms` | Unweighted mean of segment-level mean ICIs (ms) |
| `min_ici_ms`, `max_ici_ms` | Minimum and maximum segment-level mean ICIs (ms), not individual intervals |
| `mean_rate` | 1000 / mean_ici_ms (clicks/s) |
| `max_rate` | Maximum segment-level repetition rate (clicks/s) |
| `median_acf_ici_ms` | Median dominant autocorrelation lag (ms) |
| `relative_threshold_variability` | (Maximum − minimum) / median of mean ICI estimates across thresholds; proportion |
| `stable` | TRUE if variability < 0.10; FALSE otherwise; NA if not assessable |

`*_check.png`: filtered waveform, detected peaks, 30-ms zoom and ICIs from valid segments, with autocorrelation estimates.

`sessionInfo.txt`: R and package version information.

## Interpretation and limitations

Autocorrelation provides a complementary periodicity check, not independent validation. The 10% stability criterion is operational and does not automatically exclude recordings. At 48 kHz, the 0.7-ms separation is rounded to 34 samples, limiting the detectable repetition rate to approximately 1412 clicks/s. Results describe the selected excerpts, not necessarily entire squeals.

## Reproducibility notes

The first sample is assigned time zero, division by the local envelope mean is protected against zero, and only ICIs whose two pulses belong to the same segment are retained. The script records R and package versions. The current implementation has not been executed against the original WAV files during this revision; verify the outputs against the reference analysis before using them in a publication. The input file list can be adapted to other datasets.

## Squeal internal structure

The `Squeal_internal_structure.R` script complements the ICI analysis by generating a fine-scale waveform illustrating the pulsed structure of sperm whale squeals and the measurement of inter-click intervals.

The script uses the same click detection parameters as the ICI analysis and displays a 10-ms segment of the original, unfiltered waveform with normalized amplitude.

Figures are exported in TIFF (600 dpi), PNG and PDF formats, together with processing parameters and R session information.

![Internal structure of a sperm whale squeal](figures/E424.PAM165959_SQ07_internal_structure.png)

*Individual click amplitude peaks within a 10-ms waveform segment of a convex squeal (E424, SQ07), illustrating the inter-click interval (ICI).*

# Acoustic context visualization

The `Squeal_acoustic_context_figure.R` script generates publication-quality figures combining acoustic annotations, normalized waveforms and spectrograms to illustrate the acoustic context of sperm whale squeals.

### Input data

- WAV audio excerpt.
- Corresponding Raven selection table (.txt).
- Start time of the excerpt relative to the original acoustic recording.
- Recording channel and encounter identifier.

### Spectrogram settings

| Parameter | Value |
|---|---|
| Sampling frequency | 48 kHz |
| FFT size | 512 samples |
| Window function | Hann |
| Overlap | 87.5% |
| Displayed frequency range | 0–20 kHz |
| PSD colour limits | −125 to −60 dB FS/Hz |
| Colour palette | Viridis |

### Required R packages

```r
install.packages(c("tuneR", "ggplot2", "dplyr", "viridis", "patchwork", "scales"))
```

### Outputs

- High-resolution TIFF figures (600 dpi).
- PNG and PDF figures.
- Synchronized acoustic annotations (CSV).
- Spectrogram and figure parameters (CSV).
- R session information for computational reproducibility.

The script calculates power spectral density from the original digital audio samples without applying filtering or noise reduction. Peak normalization is applied exclusively to the waveform visualization. Acoustic annotations are synchronized using their original temporal coordinates.


### Example output

![Acoustic context of sperm whale squeals](figures/E422_acoustic_context.png)

Acoustic sequence recorded during sperm whale encounter E422 on 20 May 2026 at 16:11:55 UTC.



# Squeal contour visualization

The `Squeal_contour_visualization.R` script generates a multipanel figure illustrating six sperm whale squeal contour categories following Weir et al. (2007): downsweep, upsweep, flat, concave, convex and variable.

Representative audio excerpts are manually selected in Raven. Spectrograms are generated using the following parameters:

- Sampling rate: 48 kHz
- FFT size: 512
- Window function: Hann
- Overlap: 87.5%
- Displayed frequency range: 0–12 kHz
- PSD range: −125 to −60 dB FS/Hz
- Colour palette: Viridis
- Panel aspect ratio: 1:1

No filtering or peak amplitude normalization is applied. All spectrograms share the same PSD colour scale.

The script exports publication-quality figures in TIFF (600 dpi), PNG and PDF formats, together with a CSV file containing the processing parameters and a record of the R session information.

### Example output

![Representative sperm whale squeal contours](figures/Squeal_contours.png)

*Spectrograms of six different squeal contours following Weir et al. (2007): (A) downsweep; (B) upsweep; (C) flat; (D) concave; (E) convex; and (F) variable.*
