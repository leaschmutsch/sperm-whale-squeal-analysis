# Sperm whale squeals: inter-click interval (ICI) and click repetition rate analysis
# Custom R implementation informed by the methodological approach
# described in Weir et al. (2007).
# Developed independently with AI-assisted programming (Claude).
# No source code from Weir et al. (2007) was reused or modified.
# Automated analysis and optional manual validation
# Run sections 1, 2 and 5 (Source runs the standard analysis).
# Sections 3 and 4: optional functions; calls are commented out.
# See README.md. WAV files: clean excerpts selected in Raven.
# Set the working directory before running.

# ---------------------------------------------------------------------
# SECTION 1. PACKAGES AND FUNCTIONS
# ---------------------------------------------------------------------
# install.packages(c("tuneR", "signal", "seewave", "pracma"))   # first use only
library(tuneR); library(signal); library(seewave); library(pracma)

fill_edges <- function(z) {          # fill edge NAs with the nearest valid value
  v <- which(!is.na(z))
  if (!length(v)) stop("Local window too long or invalid signal")
  z[seq_len(v[1] - 1)] <- z[v[1]]
  if (v[length(v)] < length(z)) z[(v[length(v)] + 1):length(z)] <- z[v[length(v)]]
  z
}

analyse_squeal <- function(file,
                           band          = c(500, 8000),  # Hz, band-pass
                           ici_min_ms     = 0.7,           # minimum peak separation (ms)
                           relative_threshold     = 1.1,           # peak > threshold x local envelope level
                           local_window_ms = 20,            # local level window
                           seg_ms         = 10,            # 10-ms segments (Weir)
                           min_ici_seg    = 5,             # minimum ICIs per segment
                           save_png    = TRUE) {

  w  <- readWave(file); fs <- w@samp.rate
  x  <- as.numeric(w@left); x <- x - mean(x); if (max(abs(x)) == 0) stop("Constant signal"); x <- x / max(abs(x))

  bf <- butter(3, c(band[1], min(band[2], 0.45 * fs)) / (fs / 2), type = "pass")
  xf <- as.numeric(filtfilt(bf, x))                          # zero-phase filtering: no phase shift

  e  <- as.numeric(env(xf, f = fs, envt = "hil", plot = FALSE))
  k  <- round(local_window_ms / 1000 * fs)
  local_level <- pmax(fill_edges(as.numeric(stats::filter(e, rep(1 / k, k), sides = 2))), .Machine$double.eps)

  pk <- findpeaks(e / local_level, minpeakheight = relative_threshold,
                  minpeakdistance = round(ici_min_ms / 1000 * fs))
  if (is.null(pk) || nrow(pk) < 3) stop("Too few peaks detected: lower relative_threshold")
  idx <- sort(pk[, 2]); t <- (idx - 1) / fs                        # peak times (s)

  d <- data.frame(t = t[-1], ici = diff(t) * 1000)           # individual ICI (ms)
  # Segment indices calculated in samples to avoid rounding errors.
  segment_samples <- round(seg_ms / 1000 * fs)
  d$seg <- (idx[-1] - idx[1]) %/% segment_samples
  start_segment <- (head(idx, -1) - idx[1]) %/% segment_samples
  d <- d[d$seg == start_segment, ] # both pulses within the same segment
  train_ms <- (max(t) - t[1]) * 1000
  d <- d[(d$seg + 1) * segment_samples <= max(idx) - idx[1], ]                  # complete segments only
  n_ici <- table(d$seg)
  d <- d[d$seg %in% as.integer(names(n_ici)[n_ici >= min_ici_seg]), ]
  if (nrow(d) == 0) stop("No valid segments")
  s <- aggregate(ici ~ seg, d, mean); s$rate <- 1000 / s$ici
  s$centre_time <- t[1] + (s$seg + 0.5) * seg_ms / 1000

  # Complementary diagnostic: autocorrelation-based ICI per segment
  lag_min <- round(0.0005 * fs); lag_max <- round(0.0025 * fs)
  s$ici_acf <- sapply(s$seg, function(sg) {
    i0 <- round((t[1] + sg * seg_ms / 1000) * fs) + 1
    z  <- e[i0:(i0 + round(seg_ms / 1000 * fs) - 1)]
    a  <- acf(z - mean(z), lag.max = lag_max, plot = FALSE)$acf[, 1, 1]
    (which.max(a[(lag_min + 1):(lag_max + 1)]) + lag_min - 1) / fs * 1000
  })

  if (save_png) {                                         # diagnostic PNG figure
    png(sub("\\.wav$", "_check.png", file, ignore.case = TRUE),
        width = 1400, height = 1100, res = 130)
    par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
    tt <- (seq_along(xf) - 1) / fs
    plot(tt, xf, type = "l", xlab = "s", ylab = "Filtered amplitude", main = basename(file))
    points(t, xf[idx], col = "red", pch = 20, cex = 0.6)
    c0 <- median(t); z <- tt > c0 - 0.015 & tt < c0 + 0.015
    plot(tt[z], xf[z], type = "l", xlab = "s", ylab = "Zoom 30 ms")
    abline(v = t[t > min(tt[z]) & t < max(tt[z])], col = "red")
    plot(d$t, d$ici, pch = 20, xlab = "s", ylab = "ICI (ms)", ylim = c(0, max(2, max(d$ici))))
    points(s$centre_time, s$ici, col = "blue", pch = 15)
    points(s$centre_time, s$ici_acf, col = "red", pch = 1)
    legend("topright", c("Individual ICI", "10-ms segment mean", "Autocorrelation"),
           pch = c(20, 15, 1), col = c("black", "blue", "red"), bty = "n", cex = 0.8)
    dev.off()
  }

  data.frame(file = basename(file), fs = fs, dur_s = length(x) / fs,
             n_clicks = length(t), n_seg = nrow(s),
             mean_ici_ms = mean(s$ici), min_ici_ms = min(s$ici), max_ici_ms = max(s$ici),
             mean_rate = 1000 / mean(s$ici), max_rate = max(s$rate),
             median_acf_ici_ms = median(s$ici_acf))
}

# As analyse_squeal, but reports errors and returns NULL
safe_analyse <- function(file, threshold, png = FALSE, ici_min_ms = 0.7) {
  tryCatch(analyse_squeal(file, relative_threshold = threshold, ici_min_ms = ici_min_ms, save_png = png),
           error = function(e) {
             message("  [", basename(file), " | threshold ", threshold, "] ", conditionMessage(e))
             NULL })
}

# Same filtering and envelope as analyse_squeal. Keep settings consistent
# between the main analysis and optional manual validation.
prepare_relative <- function(file, band = c(500, 8000), local_window_ms = 20) {
  w <- readWave(file); fs <- w@samp.rate
  x <- as.numeric(w@left); x <- x - mean(x); if (max(abs(x)) == 0) stop("Constant signal"); x <- x / max(abs(x))
  bf <- butter(3, c(band[1], min(band[2], 0.45 * fs)) / (fs / 2), type = "pass")
  xf <- as.numeric(filtfilt(bf, x))
  e  <- as.numeric(env(xf, f = fs, envt = "hil", plot = FALSE))
  k  <- round(local_window_ms / 1000 * fs)
  local_level <- pmax(fill_edges(as.numeric(stats::filter(e, rep(1 / k, k), sides = 2))), .Machine$double.eps)
  list(file = file, fs = fs, xf = xf, rel = e / local_level, dur = length(x) / fs)
}
detect_peaks <- function(pr, relative_threshold, ici_min_ms = 0.7) {
  pk <- findpeaks(pr$rel, minpeakheight = relative_threshold,
                  minpeakdistance = round(ici_min_ms / 1000 * pr$fs))
  if (is.null(pk)) return(numeric(0))
  sort(pk[, 2] - 1) / pr$fs
}

# ---------------------------------------------------------------------
# SECTION 2. INPUT FILES (clean squeal excerpts)
# ---------------------------------------------------------------------
files <- c("E373.PAM135815_SQ01.wav", "E373.PAM160000_SQ01.wav",
              "E422.PAM160000_SQ13.wav", "E422.PAM160000_SQ4.wav",
              "E422.PAM160000_SQ5.wav", "E422.PAM160000_SQ6.wav",
              "E422.PAM160000_SQ24.wav", "E424.PAM165959_SQ07.wav",
              "E424.PAM165959_SQ08.wav", "E424.PAM165959_SQ036.wav")
print(files[!file.exists(files)])          # missing files (character(0) = none)
if (any(!file.exists(files))) stop("Missing WAV files: check names and working directory")
length(files)

# ---------------------------------------------------------------------
# SECTION 3 (OPTIONAL). RANDOM WINDOWS FOR MANUAL CLICK COUNTS (run ONCE)
# ---------------------------------------------------------------------
manual_windows <- function(files, n_windows = 3, width = 0.02, seed = 42,
                            output = "manual_counts.csv") {
  if (length(files) < 2) stop("At least two files are required")
  if (file.exists(output)) stop("CSV already exists; rename it before generating new windows")
  set.seed(seed)
  group <- sample(rep(c("calibration", "test"), length.out = length(files)))
  rows <- list()
  for (i in seq_along(files)) {
    pr <- prepare_relative(files[i]); tt <- (seq_along(pr$xf) - 1) / pr$fs
    if (0.90 * pr$dur < width) stop("Excerpt too short for manual windows")
    t0 <- round(sort(runif(n_windows, 0.05 * pr$dur, 0.95 * pr$dur - width)), 4)
    for (j in seq_len(n_windows)) {
      png(sprintf("window_%02d_%d.png", i, j), width = 1400, height = 500, res = 130)
      z <- tt >= t0[j] & tt < t0[j] + width
      plot(tt[z], pr$xf[z], type = "l", xlab = "Time (s)", ylab = "",
           main = sprintf("%s | window %d | start %.4f s", basename(files[i]), j, t0[j]))
      abline(v = seq(t0[j], t0[j] + width, by = 0.001), col = "grey85")   # 1 line per ms
      dev.off()
      rows[[length(rows) + 1]] <- data.frame(file = files[i], group = group[i],
                                              window = j, t0 = t0[j], width = width,
                                              n_manual = NA)
    }
  }
  table_data <- do.call(rbind, rows)
  write.csv2(table_data, output, row.names = FALSE)
  table_data
}

# manual_windows(files)    # <- uncomment and run ONCE
# Open manual_counts.csv and count clicks in each window_XX_Y.png
# (grey lines mark 1 ms), enter counts in n_manual and save
# as a semicolon-delimited CSV. Count WITHOUT viewing automated detections.
# Ensure that t0 retains its decimal precision when saving.

# ---------------------------------------------------------------------
# SECTION 4 (OPTIONAL). THRESHOLD SELECTION FROM MANUAL COUNTS
# ---------------------------------------------------------------------
validate_threshold <- function(csv = "manual_counts.csv", thresholds = seq(0.7, 1.4, 0.1)) {
  m <- read.csv2(csv, stringsAsFactors = FALSE)
  m <- m[!is.na(m$n_manual), ]
  if (!nrow(m) || !all(c("calibration", "test") %in% m$group)) stop("Complete counts for both groups")
  if (any(m$n_manual < 0 | m$n_manual %% 1 != 0)) stop("Invalid manual counts")
  prep <- lapply(unique(m$file), prepare_relative); names(prep) <- unique(m$file)
  res <- do.call(rbind, lapply(thresholds, function(u) {
    n_auto <- unname(mapply(function(f, t0, an) {
      t <- detect_peaks(prep[[f]], u); sum(t >= t0 & t < t0 + an) }, m$file, m$t0, m$width))
    data.frame(relative_threshold = u, group = m$group, file = m$file,
               n_manual = m$n_manual, n_auto = n_auto)
  }))
  res$error     <- res$n_auto - res$n_manual
  res$abs_error <- abs(res$error)
  res$err_rel   <- ifelse(res$n_manual > 0, res$error / res$n_manual, NA_real_)
  summary <- aggregate(res[c("error", "abs_error", "err_rel")], res[c("relative_threshold", "group")], function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
  print(summary)
  cal   <- summary[summary$group == "calibration", ]
  u_opt <- cal$relative_threshold[which.min(cal$abs_error)]
  cat("\nThreshold with lowest calibration error:", u_opt, "\n",
      "Error in TEST squeals:\n")
  print(summary[summary$group == "test" & summary$relative_threshold == u_opt, ])
  invisible(list(details = res, summary = summary, threshold = u_opt))
}

# val <- validate_threshold()       # <- uncomment and run after completing the CSV

# ---------------------------------------------------------------------
# SECTION 5. FINAL ANALYSIS WITH ONE THRESHOLD FOR ALL FILES
# ---------------------------------------------------------------------
THRESHOLD <- 1.1                  # default settings; change for additional tests
ICI_MIN_MS <- 0.7

threshold_stability <- function(f, u, delta = 0.2, ici_min_ms = 0.7) {
  us <- u + c(-delta, -delta / 2, 0, delta / 2, delta)
  r  <- do.call(rbind, lapply(us, function(x) safe_analyse(f, x, ici_min_ms = ici_min_ms)))
  if (is.null(r) || nrow(r) < length(us)) return(NA_real_)
  (max(r$mean_ici_ms) - min(r$mean_ici_ms)) / median(r$mean_ici_ms)
}

if (is.na(THRESHOLD)) {
  message("THRESHOLD undefined: enter a value; manual validation is optional.")
} else {
  results <- do.call(rbind, lapply(files, function(f) {
    r <- safe_analyse(f, THRESHOLD, png = TRUE, ici_min_ms = ICI_MIN_MS)
    if (is.null(r)) return(NULL)
    r$relative_threshold_variability <- threshold_stability(f, THRESHOLD, ici_min_ms = ICI_MIN_MS)
    r$stable <- r$relative_threshold_variability < 0.10
    r
  }))
  if (is.null(results)) stop("No file produced results")
  print(results[, c("file", "n_clicks", "n_seg", "mean_ici_ms", "min_ici_ms", "max_ici_ms",
                       "mean_rate", "relative_threshold_variability", "stable")])
  write.csv2(results, "ICI_results.csv", row.names = FALSE)
  writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
}