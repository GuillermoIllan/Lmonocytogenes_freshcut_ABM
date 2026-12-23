# Metricas de deteccion, calculadas de forma exacta a partir de las probabilidades de deteccion por ronda.
#
# Decision tras el piloto (3-nov-2026): la zona 1 esta contaminada en 43-52 de las 52 semanas del ano 2,
# asi que un episodio definido a nivel de zona empezaria en el ano 1 y no terminaria nunca. Por eso los
# episodios de zona 1 se definen POR PUNTO, sobre los 24 puntos de equipo de zona 1 (sin los operarios),
# aplicando las reglas siguientes a la serie de contaminacion de cada punto.
#
# Episodio (de una serie): empieza en la primera instantanea contaminada tras al menos una semana (o el
# inicio de la simulacion) sin ninguna; termina en la primera semana sin ninguna. Una semana esta
# "contaminada" si la serie lo esta en alguna de sus 20 instantaneas (PRE/H4/END/POST x lunes-viernes).
# Los episodios aun abiertos al final de la iteracion con < 4 semanas observadas se censuran (se excluyen
# de las proporciones).
# Deteccion directa: algun positivo de zona 1 en las rondas con tick en [inicio, inicio + min(4 sem, duracion)).
# Deteccion indirecta: algun positivo en cualquier zona en las rondas con tick en [inicio, fin).

DET_WINDOW <- 4L * WEEK_TICKS
LOG_FLOOR  <- -50     # sustituto de log(0): mantiene finitas las sumas acumuladas (exp(-50) ~ 2e-22)

z1_episodes <- function(z1any) {
  wk <- tapply(z1any, SNAPS$week, any)
  r <- rle(as.logical(wk))
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  on <- which(r$values)
  if (!length(on)) return(data.table(start_week = integer(0), start_tick = integer(0), end_tick = integer(0),
                                     open = logical(0), censored = logical(0)))
  ep <- data.table(start_week = starts[on], end_week = ends[on])
  ep[, start_tick := vapply(start_week, function(w) SNAPS[week == w & z1any[k], min(tick)], 0)]
  ep[, open := end_week == N_WEEKS]
  ep[, end_tick := fifelse(open, TICK_END, WEEK_TICKS * end_week)]      # inicio de la primera semana limpia
  ep[, censored := open & (end_tick - start_tick) < DET_WINDOW]
  ep[, end_week := NULL][]
}

# Episodios por punto de zona 1: z1_episodes() sobre la serie de cada punto de equipo de zona 1.
z1_point_episodes <- function(cont, U) {
  pts <- U[zone == 1L & !operator, idx]
  ep <- rbindlist(lapply(pts, function(i) { e <- z1_episodes(cont[, i]); if (nrow(e)) e[, i := i] else NULL }), use.names = TRUE)
  if (!nrow(ep)) ep <- cbind(z1_episodes(logical(N_SNAP)), i = integer(0))
  ep
}

# Sumas acumuladas del log de no deteccion por plan, para consultas por intervalo.
# rounds: data.table(plan, tick, lnq) con lnq = log P(sin deteccion en la ronda).
cum_index <- function(rounds) {
  o <- order(rounds$plan, rounds$tick)
  list(key = rounds$plan[o] * 1e5 + rounds$tick[o], cs = cumsum(pmax(rounds$lnq[o], LOG_FLOOR)))
}
# Suma de lnq sobre las rondas de `plan` con tick en [a, b).
cum_query <- function(ci, plan, a, b) {
  at <- function(t) { j <- findInterval(plan * 1e5 + t - 0.5, ci$key); c(0, ci$cs)[j + 1L] }
  at(b) - at(a)
}

# Proporcion detectada para cada plan x episodio (vectorizada sobre los pares).
episode_detection <- function(ci_z1, ci_any, plans, ep) {
  if (!nrow(ep)) return(data.table(plan = integer(0)))
  q <- CJ(plan = plans, e = seq_len(nrow(ep)))
  q[, `:=`(a = ep$start_tick[e], b = ep$end_tick[e])]
  q[, det4 := 1 - exp(cum_query(ci_z1, plan, a, pmin(a + DET_WINDOW, b)))]
  q[, ind  := 1 - exp(cum_query(ci_any, plan, a, b))]
  q[]
}

# Curva de tiempo hasta la deteccion: para t = 1..T semanas, F(t) = P(deteccion directa en [a, min(a + t sem, b))).
# Los episodios abiertos al final solo contribuyen mientras a + t sem <= TICK_END.
TTD_WEEKS <- 1:26
ttd_curve <- function(ci_z1, plans, ep, weeks = TTD_WEEKS) {
  if (!nrow(ep)) return(list(sum = matrix(0, length(plans), length(weeks)), risk = numeric(length(weeks))))
  risk <- vapply(weeks, function(t) sum(!ep$open | ep$start_tick + t * WEEK_TICKS <= TICK_END), 0)
  S <- vapply(weeks, function(t) {
    q <- CJ(plan = plans, e = seq_len(nrow(ep)))
    at_risk <- !ep$open[q$e] | ep$start_tick[q$e] + t * WEEK_TICKS <= TICK_END
    a <- ep$start_tick[q$e]
    f <- 1 - exp(cum_query(ci_z1, q$plan, a, pmin(a + t * WEEK_TICKS, ep$end_tick[q$e])))
    rowsum(f * at_risk, q$plan, reorder = TRUE)[, 1]
  }, numeric(length(plans)))
  list(sum = matrix(S, ncol = length(weeks)), risk = risk)
}
