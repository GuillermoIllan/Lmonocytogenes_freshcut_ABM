# Modelo de deteccion del muestreo virtual (procedimiento `sample-detect` del modelo).
#
# umbral(area) = 0.1 UFC/cm2 si area <= 100 cm2; si no, 0.016 UFC/cm2
# conc <= umbral -> p = 0; umbral < conc <= 10 -> 0.90; 10 < conc <= 100 -> 0.99; > 100 -> 1
# detect_p() devuelve la probabilidad de deteccion de cada punto p_i; NetLogo sortea una Bernoulli(p_i).
# Dilucion (decision D-1): en una muestra compuesta de k esponjas cada conc se divide antes por k.

detect_threshold <- function(area) ifelse(area <= 100, 0.1, 0.016)

detect_p <- function(conc, threshold, k = 1) {
  c <- conc / k
  p <- numeric(length(c))
  p[c > threshold] <- 0.90
  p[c > 10] <- 0.99
  p[c > 100] <- 1
  p
}

# matriz p (N_SNAP x n) de una semilla; thr = U$threshold.
p_matrix <- function(conc, thr) {
  p <- detect_p(conc, rep(thr, each = nrow(conc)))
  dim(p) <- dim(conc)
  p
}

contaminated <- function(conc, thr) sweep(conc, 2, thr, `>`)

# Unidad compuesta: positiva si se detecta algun componente (componentes independientes).
composite_p <- function(p) 1 - prod(1 - p)

# ---------------------------------------------------------------------------- auxiliar del test A0
# Numero esperado de positivas del muestreo de validacion de una semilla, a partir de los estados
# exportados: viernes de las semanas 102-104 (campanas 1-3), END (estado de limpieza 0) y POST (1),
# con las filas de validation_sampling_plan.txt y validation_floor_plan.txt.
validation_expectation <- function(conc, U, model_dir = file.path(ROOT, "models")) {
  vp <- fread(file.path(model_dir, "validation_sampling_plan.txt"))
  vp[, i := match(paste0("a", agent_who), U$point_id)]
  vf <- fread(file.path(model_dir, "validation_floor_plan.txt"))
  vf[, i := match(sprintf("f%s_%s", pxcor, pycor), U$point_id)]
  rows <- rbind(vp[, .(camp = sampling_number, cstate = cleaning_state, real_zone, i, floor = FALSE)],
                vf[, .(camp = sampling_number, cstate = cleaning_state, real_zone, i, floor = TRUE)])
  stopifnot(!anyNA(rows$i))
  rows[, k := snap_k(101L + camp, 5L, fifelse(cstate == 0L, 3L, 4L))]
  rows[, p := detect_p(conc[cbind(k, i)], U$threshold[i])]
  rows[]
}
