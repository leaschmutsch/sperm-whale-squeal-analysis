# ICIs de squeals — adaptación de Weir et al. (2007)
# TFM | análisis automático y validación manual opcional
# Ejecutar secciones 1, 2 y 5 (Source ejecuta el análisis estándar).
# Secciones 3 y 4: funciones opcionales; llamadas comentadas.
# Consultar README.md. WAV: fragmentos limpios seleccionados en Raven.
# Cambiar directorio de trabajo antes de ejecutar.

# ---------------------------------------------------------------------
# SECCIÓN 1. PAQUETES Y FUNCIONES
# ---------------------------------------------------------------------
# install.packages(c("tuneR", "signal", "seewave", "pracma"))   # solo la primera vez
library(tuneR); library(signal); library(seewave); library(pracma)

rellena <- function(z) {          # rellena los NA de los bordes con el valor válido más cercano
  v <- which(!is.na(z))
  if (!length(v)) stop("Ventana local demasiado larga o señal no válida")
  z[seq_len(v[1] - 1)] <- z[v[1]]
  if (v[length(v)] < length(z)) z[(v[length(v)] + 1):length(z)] <- z[v[length(v)]]
  z
}

analiza_squeal <- function(file,
                           banda          = c(500, 8000),  # Hz, paso banda
                           ici_min_ms     = 0.7,           # separación mínima entre picos (ms)
                           umbral_rel     = 1.1,           # pico > umbral x nivel local de la envolvente
                           vent_umbral_ms = 20,            # ventana del nivel local
                           seg_ms         = 10,            # segmentos de 10 ms (Weir)
                           min_ici_seg    = 5,             # mínimo de ICIs por segmento
                           guardar_png    = TRUE) {

  w  <- readWave(file); fs <- w@samp.rate
  x  <- as.numeric(w@left); x <- x - mean(x); if (max(abs(x)) == 0) stop("Señal sin variación"); x <- x / max(abs(x))

  bf <- butter(3, c(banda[1], min(banda[2], 0.45 * fs)) / (fs / 2), type = "pass")
  xf <- as.numeric(filtfilt(bf, x))                          # fase cero: no desplaza los picos

  e  <- as.numeric(env(xf, f = fs, envt = "hil", plot = FALSE))
  k  <- round(vent_umbral_ms / 1000 * fs)
  nivel <- pmax(rellena(as.numeric(stats::filter(e, rep(1 / k, k), sides = 2))), .Machine$double.eps)

  pk <- findpeaks(e / nivel, minpeakheight = umbral_rel,
                  minpeakdistance = round(ici_min_ms / 1000 * fs))
  if (is.null(pk) || nrow(pk) < 3) stop("Muy pocos picos detectados: baja umbral_rel")
  idx <- sort(pk[, 2]); t <- (idx - 1) / fs                        # tiempos de pico (s)

  d <- data.frame(t = t[-1], ici = diff(t) * 1000)           # ICI click a click (ms)
  # Índices de segmento calculados en muestras para evitar errores de redondeo.
  ancho_seg <- round(seg_ms / 1000 * fs)
  d$seg <- (idx[-1] - idx[1]) %/% ancho_seg
  seg_inicio <- (head(idx, -1) - idx[1]) %/% ancho_seg
  d <- d[d$seg == seg_inicio, ] # ambos pulsos dentro del mismo segmento
  tren_ms <- (max(t) - t[1]) * 1000
  d <- d[(d$seg + 1) * ancho_seg <= max(idx) - idx[1], ]                  # solo segmentos completos
  n_ici <- table(d$seg)
  d <- d[d$seg %in% as.integer(names(n_ici)[n_ici >= min_ici_seg]), ]
  if (nrow(d) == 0) stop("Ningún segmento válido")
  s <- aggregate(ici ~ seg, d, mean); s$rate <- 1000 / s$ici
  s$t_centro <- t[1] + (s$seg + 0.5) * seg_ms / 1000

  # Diagnóstico complementario: ICI por autocorrelación en cada segmento
  lag_ini <- round(0.0005 * fs); lag_max <- round(0.0025 * fs)
  s$ici_acf <- sapply(s$seg, function(sg) {
    i0 <- round((t[1] + sg * seg_ms / 1000) * fs) + 1
    z  <- e[i0:(i0 + round(seg_ms / 1000 * fs) - 1)]
    a  <- acf(z - mean(z), lag.max = lag_max, plot = FALSE)$acf[, 1, 1]
    (which.max(a[(lag_ini + 1):(lag_max + 1)]) + lag_ini - 1) / fs * 1000
  })

  if (guardar_png) {                                         # figura de comprobación en un PNG
    png(sub("\\.wav$", "_check.png", file, ignore.case = TRUE),
        width = 1400, height = 1100, res = 130)
    par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
    tt <- (seq_along(xf) - 1) / fs
    plot(tt, xf, type = "l", xlab = "s", ylab = "Amplitud (filtrada)", main = basename(file))
    points(t, xf[idx], col = "red", pch = 20, cex = 0.6)
    c0 <- median(t); z <- tt > c0 - 0.015 & tt < c0 + 0.015
    plot(tt[z], xf[z], type = "l", xlab = "s", ylab = "Zoom 30 ms")
    abline(v = t[t > min(tt[z]) & t < max(tt[z])], col = "red")
    plot(d$t, d$ici, pch = 20, xlab = "s", ylab = "ICI (ms)", ylim = c(0, max(2, max(d$ici))))
    points(s$t_centro, s$ici, col = "blue", pch = 15)
    points(s$t_centro, s$ici_acf, col = "red", pch = 1)
    legend("topright", c("ICI click a click", "media por segmento de 10 ms", "autocorrelación"),
           pch = c(20, 15, 1), col = c("black", "blue", "red"), bty = "n", cex = 0.8)
    dev.off()
  }

  data.frame(archivo = basename(file), fs = fs, dur_s = length(x) / fs,
             n_clicks = length(t), n_seg = nrow(s),
             ici_medio = mean(s$ici), ici_min = min(s$ici), ici_max = max(s$ici),
             tasa_media = 1000 / mean(s$ici), tasa_max = max(s$rate),
             ici_acf_mediano = median(s$ici_acf))
}

# Igual que analiza_squeal pero sin parar si falla: avisa y devuelve NULL
safe_analiza <- function(file, umbral, png = FALSE, ici_min_ms = 0.7) {
  tryCatch(analiza_squeal(file, umbral_rel = umbral, ici_min_ms = ici_min_ms, guardar_png = png),
           error = function(e) {
             message("  [", basename(file), " | umbral ", umbral, "] ", conditionMessage(e))
             NULL })
}

# Mismo filtrado y envolvente que analiza_squeal (si cambias banda, vent_umbral_ms
# o ici_min_ms allí, cámbialos aquí también). Solo se usa en la validación manual.
prepara_rel <- function(file, banda = c(500, 8000), vent_umbral_ms = 20) {
  w <- readWave(file); fs <- w@samp.rate
  x <- as.numeric(w@left); x <- x - mean(x); if (max(abs(x)) == 0) stop("Señal sin variación"); x <- x / max(abs(x))
  bf <- butter(3, c(banda[1], min(banda[2], 0.45 * fs)) / (fs / 2), type = "pass")
  xf <- as.numeric(filtfilt(bf, x))
  e  <- as.numeric(env(xf, f = fs, envt = "hil", plot = FALSE))
  k  <- round(vent_umbral_ms / 1000 * fs)
  nivel <- pmax(rellena(as.numeric(stats::filter(e, rep(1 / k, k), sides = 2))), .Machine$double.eps)
  list(file = file, fs = fs, xf = xf, rel = e / nivel, dur = length(x) / fs)
}
picos_rel <- function(pr, umbral_rel, ici_min_ms = 0.7) {
  pk <- findpeaks(pr$rel, minpeakheight = umbral_rel,
                  minpeakdistance = round(ici_min_ms / 1000 * pr$fs))
  if (is.null(pk)) return(numeric(0))
  sort(pk[, 2] - 1) / pr$fs
}

# ---------------------------------------------------------------------
# SECCIÓN 2. ARCHIVOS (los recortes de la parte limpia de cada squeal)
# ---------------------------------------------------------------------
archivos <- c("E373.PAM135815_SQ01.wav", "E373.PAM160000_SQ01.wav",
              "E422.PAM160000_SQ13.wav", "E422.PAM160000_SQ4.wav",
              "E422.PAM160000_SQ5.wav", "E422.PAM160000_SQ6.wav",
              "E422.PAM160000_SQ24.wav", "E424.PAM165959_SQ07.wav",
              "E424.PAM165959_SQ08.wav", "E424.PAM165959_SQ036.wav")
print(archivos[!file.exists(archivos)])          # archivos que no encuentra (character(0) = ninguno)
if (any(!file.exists(archivos))) stop("Faltan WAV: revisar nombres y directorio de trabajo")
length(archivos)

# ---------------------------------------------------------------------
# SECCIÓN 3 (OPCIONAL). VENTANAS AL AZAR PARA CONTAR CLICKS A MANO (ejecutar UNA vez)
# ---------------------------------------------------------------------
ventanas_manual <- function(archivos, n_vent = 3, ancho = 0.02, semilla = 42,
                            salida = "conteo_manual.csv") {
  if (length(archivos) < 2) stop("Se requieren al menos dos archivos")
  if (file.exists(salida)) stop("El CSV ya existe; renómbralo antes de generar nuevas ventanas")
  set.seed(semilla)
  grupo <- sample(rep(c("calibracion", "prueba"), length.out = length(archivos)))
  filas <- list()
  for (i in seq_along(archivos)) {
    pr <- prepara_rel(archivos[i]); tt <- (seq_along(pr$xf) - 1) / pr$fs
    if (0.90 * pr$dur < ancho) stop("Fragmento demasiado corto para ventanas manuales")
    t0 <- round(sort(runif(n_vent, 0.05 * pr$dur, 0.95 * pr$dur - ancho)), 4)
    for (j in seq_len(n_vent)) {
      png(sprintf("ventana_%02d_%d.png", i, j), width = 1400, height = 500, res = 130)
      z <- tt >= t0[j] & tt < t0[j] + ancho
      plot(tt[z], pr$xf[z], type = "l", xlab = "Time (s)", ylab = "",
           main = sprintf("%s | ventana %d | inicio %.4f s", basename(archivos[i]), j, t0[j]))
      abline(v = seq(t0[j], t0[j] + ancho, by = 0.001), col = "grey85")   # 1 línea por ms
      dev.off()
      filas[[length(filas) + 1]] <- data.frame(archivo = archivos[i], grupo = grupo[i],
                                              ventana = j, t0 = t0[j], ancho = ancho,
                                              n_manual = NA)
    }
  }
  tabla <- do.call(rbind, filas)
  write.csv2(tabla, salida, row.names = FALSE)
  tabla
}

# ventanas_manual(archivos)    # <- quita el # y ejecútalo UNA vez
# Después, abre conteo_manual.csv, cuenta los clicks de cada ventana_XX_Y.png
# (las líneas grises marcan 1 ms), escribe el número en la columna n_manual y guarda
# como CSV con separador ";". Cuenta SIN mirar los picos que detecta el algoritmo.
# Comprueba al guardar que la columna t0 no ha perdido decimales.

# ---------------------------------------------------------------------
# SECCIÓN 4 (OPCIONAL). ELEGIR EL UMBRAL CON TUS CONTEOS (tras rellenar el CSV)
# ---------------------------------------------------------------------
valida_umbral <- function(csv = "conteo_manual.csv", umbrales = seq(0.7, 1.4, 0.1)) {
  m <- read.csv2(csv, stringsAsFactors = FALSE)
  m <- m[!is.na(m$n_manual), ]
  if (!nrow(m) || !all(c("calibracion", "prueba") %in% m$grupo)) stop("Completar conteos de ambos grupos")
  if (any(m$n_manual < 0 | m$n_manual %% 1 != 0)) stop("Conteos manuales no válidos")
  prep <- lapply(unique(m$archivo), prepara_rel); names(prep) <- unique(m$archivo)
  res <- do.call(rbind, lapply(umbrales, function(u) {
    n_auto <- unname(mapply(function(f, t0, an) {
      t <- picos_rel(prep[[f]], u); sum(t >= t0 & t < t0 + an) }, m$archivo, m$t0, m$ancho))
    data.frame(umbral_rel = u, grupo = m$grupo, archivo = m$archivo,
               n_manual = m$n_manual, n_auto = n_auto)
  }))
  res$error     <- res$n_auto - res$n_manual
  res$abs_error <- abs(res$error)
  res$err_rel   <- ifelse(res$n_manual > 0, res$error / res$n_manual, NA_real_)
  resumen <- aggregate(res[c("error", "abs_error", "err_rel")], res[c("umbral_rel", "grupo")], function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
  print(resumen)
  cal   <- resumen[resumen$grupo == "calibracion", ]
  u_opt <- cal$umbral_rel[which.min(cal$abs_error)]
  cat("\nUmbral con menor error en calibración:", u_opt, "\n",
      "Su error en los squeals de PRUEBA:\n")
  print(resumen[resumen$grupo == "prueba" & resumen$umbral_rel == u_opt, ])
  invisible(list(detalle = res, resumen = resumen, umbral = u_opt))
}

# val <- valida_umbral()       # <- quita el # y ejecútalo tras rellenar el CSV

# ---------------------------------------------------------------------
# SECCIÓN 5. ANÁLISIS FINAL con UN solo umbral para todos
# ---------------------------------------------------------------------
UMBRAL <- 1.1                  # configuración del TFM; cambiar para pruebas
ICI_MIN_MS <- 0.7

estabilidad <- function(f, u, delta = 0.2, ici_min_ms = 0.7) {
  us <- u + c(-delta, -delta / 2, 0, delta / 2, delta)
  r  <- do.call(rbind, lapply(us, function(x) safe_analiza(f, x, ici_min_ms = ici_min_ms)))
  if (is.null(r) || nrow(r) < length(us)) return(NA_real_)
  (max(r$ici_medio) - min(r$ici_medio)) / median(r$ici_medio)
}

if (is.na(UMBRAL)) {
  message("UMBRAL sin definir: indica un valor; la validación manual es opcional.")
} else {
  resultados <- do.call(rbind, lapply(archivos, function(f) {
    r <- safe_analiza(f, UMBRAL, png = TRUE, ici_min_ms = ICI_MIN_MS)
    if (is.null(r)) return(NULL)
    r$var_rel_umbral <- estabilidad(f, UMBRAL, ici_min_ms = ICI_MIN_MS)
    r$estable <- r$var_rel_umbral < 0.10
    r
  }))
  if (is.null(resultados)) stop("Ningún archivo produjo resultados")
  print(resultados[, c("archivo", "n_clicks", "n_seg", "ici_medio", "ici_min", "ici_max",
                       "tasa_media", "var_rel_umbral", "estable")])
  write.csv2(resultados, "resultados_ICI.csv", row.names = FALSE)
  writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
}