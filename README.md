# Sperm whale squeals — ICI and click repetition rate analysis

Material suplementario del TFM. Script en R basado en una adaptación de Weir et al. (2007). La validación manual de pulsos (secciones 3 y 4) se conserva como procedimiento opcional para futuros análisis; no se presupone que se haya realizado en el TFM.

## Datos de entrada y requisitos

- R y RStudio; paquetes `tuneR`, `signal`, `seewave`, `pracma`.
- Diez archivos WAV a 48 kHz, correspondientes a fragmentos limpios seleccionados y recortados manualmente en Raven mediante inspección de espectrogramas, sin solapamiento con clicks ni chirrups.
- El script utiliza el canal izquierdo (o el único canal si es mono).

Instalar paquetes una sola vez:

```r
install.packages(c("tuneR", "signal", "seewave", "pracma"))
```

## Ejecución

1. Guardar el script y los WAV en una carpeta de trabajo. Abrir el script en RStudio y establecer esa carpeta mediante `setwd("ruta/a/carpeta")`.
2. Revisar los nombres de archivos en la sección 2. El script se detiene si falta alguno.
3. Ejecutar las secciones 1, 2 y 5, o pulsar Source para ejecutar el análisis estándar. Las llamadas de validación manual están comentadas.
4. Guardar los resultados antes de repetir el análisis: los CSV y PNG del análisis estándar se sobrescriben.

## Parámetros del TFM

| Parámetro | Valor |
|---|---|
| Filtro Butterworth, orden por pasada | 3 |
| Banda | 500–8000 Hz |
| Filtrado | adelante y atrás |
| Envolvente | Hilbert |
| Media móvil local | 20 ms |
| Umbral relativo | 1.1 |
| Separación mínima | 0.7 ms |
| Segmentos completos no solapados | 10 ms |
| ICIs mínimos por segmento | 5 |
| Rango de retardos ACF | 0.5–2.5 ms |
| Sensibilidad del umbral | 0.9–1.3, paso 0.1 |
| Estabilidad | variabilidad relativa < 10 % |

## Organización del código

1. Paquetes y funciones: preprocesamiento, detección de máximos de envolvente relativa, ICIs, tasas y autocorrelación.
2. Archivos: lista de los diez recortes.
3. Opcional: `ventanas_manual(archivos)` genera tres ventanas aleatorias de 20 ms por archivo (semilla 42) y un CSV de conteos. Completar `n_manual` sin consultar detecciones automáticas. Conservar separador `;` y decimales. No volver a generar el CSV sin guardar el anterior.
4. Opcional: `val <- valida_umbral()` compara conteos manuales y automáticos para umbrales de 0.7 a 1.4. Selecciona el menor error absoluto medio en calibración y muestra el error en el grupo de prueba. Los grupos se asignan por archivo, no por ventana. No cambia automáticamente la configuración del TFM. El error relativo no se define para conteos manuales de cero. La separación usada por estas funciones es 0.7 ms por defecto.
5. Análisis final: `UMBRAL <- 1.1` e `ICI_MIN_MS <- 0.7`. Cambiar estas variables para futuras pruebas; la sensibilidad usa la misma separación mínima.

## Pruebas adicionales

Tras ejecutar las secciones 1 y 2, comparar separaciones sin generar figuras:

```r
comparacion <- do.call(rbind, lapply(archivos, function(f) {
  do.call(rbind, lapply(c(0.5, 0.7), function(m) {
    r <- analiza_squeal(f, ici_min_ms = m, umbral_rel = 1.1,
                        guardar_png = FALSE)
    r$separacion_min_ms <- m
    r
  }))
}))
write.csv2(comparacion, "comparacion_separaciones.csv", row.names = FALSE)
```

## Salidas

`resultados_ICI.csv` (separador punto y coma, decimal coma):

| Columna | Interpretación |
|---|---|
| archivo, fs, dur_s | WAV, frecuencia de muestreo (Hz), duración (s) |
| n_clicks | Picos detectados en todo el fragmento |
| n_seg | Segmentos válidos |
| ici_medio | Media no ponderada de los ICIs medios por segmento (ms) |
| ici_min, ici_max | Extremos de las medias por segmento (ms), no ICIs individuales |
| tasa_media | 1000 / ici_medio (pulsos/s) |
| tasa_max | Máxima tasa por segmento (pulsos/s) |
| ici_acf_mediano | Mediana de retardos dominantes de autocorrelación (ms) |
| var_rel_umbral | (máximo - mínimo) / mediana de los ICIs medios al variar umbral; proporción |
| estable | TRUE si variabilidad < 0.10; FALSE si no; NA si no evaluable |

`*_check.png`: forma de onda filtrada, picos, zoom de 30 ms e ICIs de segmentos válidos con estimaciones ACF. `sessionInfo.txt`: versiones de R y paquetes.

## Interpretación y límites

La autocorrelación es una comprobación complementaria, no una validación independiente. El criterio del 10 % es operativo y no excluye automáticamente grabaciones. La separación de 0.7 ms se redondea a 34 muestras a 48 kHz, limitando la tasa detectable a aproximadamente 1412 pulsos/s. Los resultados describen los fragmentos seleccionados, no necesariamente squeals completos.

## Cambios respecto al script recibido

Se actualizaron los nombres SQ13 y SQ08 y el umbral predeterminado. Se corrigió el origen temporal de los picos (primera muestra = 0), se protegió la división por el nivel local y se restringieron los ICIs a pares de pulsos dentro del mismo segmento, usando índices de muestra para asignarlos. Se añadieron controles básicos y registro de versiones. Estas correcciones pueden modificar resultados respecto a versiones anteriores, especialmente si se incluían ICIs que cruzaban límites de segmento. Volver a ejecutar y contrastar con la tabla definitiva antes de depositar el TFM. Si se usa esta versión, describir en metodología que ambos pulsos deben pertenecer al mismo segmento. No se ha ejecutado el script con los WAV originales ni comprobado en un entorno R en esta revisión.
