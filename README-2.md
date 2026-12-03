# Sperm whale squeals — ICI and click repetition rate analysis

This repository provides a custom R implementation for the analysis of inter-click intervals (ICIs) and click repetition rates in sperm whale (*Physeter macrocephalus*) squeals.

The analytical approach was informed by the methodology described in Weir et al. (2007), including the use of 10-ms analysis segments. The code was developed independently with AI-assisted programming (Claude), without reusing or modifying any source code from Weir et al. (2007).

The implementation includes automated pulse detection, signal processing, segment-based temporal analysis, autocorrelation and threshold sensitivity analysis. Manual count validation (Sections 3 and 4) is retained as an optional procedure for future analyses and has not been performed for the analysis documented here.

## Input data and requirements

- R and RStudio; packages `tuneR`, `signal`, `seewave` and `pracma`.
- Ten WAV files sampled at 48 kHz, containing acoustically clean squeal excerpts manually selected and cropped in Raven through visual inspection of spectrograms, without temporal overlap with clicks or chirrups.
- The script uses the left channel (or the only channel for mono recordings).

Install the packages once:

```r
install.packages(c("tuneR", "signal", "seewave", "pracma"))
```

## Running the analysis

1. Save `squeal_ICI_analysis.R` and the WAV files in a working directory. Open the script in RStudio and set that directory using `setwd("path/to/folder")`.
2. Check the filenames in Section 2. The script stops if any are missing.
3. Run Sections 1, 2 and 5, or click **Source** to run the standard analysis. Optional manual validation calls are commented out.
4. Save the results before repeating the analysis: standard CSV and PNG outputs are overwritten. Individual files that fail analysis are reported in the console and omitted from the results; check that all ten files are represented.

## Default analysis settings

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

## Script structure

1. **Packages and functions:** signal preprocessing, relative-envelope peak detection, ICIs, repetition rates and autocorrelation.
2. **Input files:** list of the ten excerpts.
3. **Optional manual counting:** `manual_windows(files)` generates three random 20-ms windows per file (seed 42) and a count CSV. Complete `n_manual` without consulting automated detections. Preserve the semicolon delimiter and decimal precision. Back up the CSV before generating new windows.
4. **Optional threshold validation:** `val <- validate_threshold()` compares manual and automated counts across thresholds from 0.7 to 1.4. It selects the lowest mean absolute count error in the calibration group and reports the error in the test group. Groups are assigned by file, not by window. The default analysis settings are not automatically changed. Relative count error is undefined for zero manual counts. These functions use a minimum peak separation of 0.7 ms by default.
5. **Final analysis:** `THRESHOLD <- 1.1` and `ICI_MIN_MS <- 0.7`. Change these variables for further tests. Threshold sensitivity uses the same minimum peak separation as the final analysis.

## Additional tests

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

## Outputs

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
