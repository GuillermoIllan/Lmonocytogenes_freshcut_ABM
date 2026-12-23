# Episodios largos de un punto: descriptivos, no forman parte del criterio.
#
# Un episodio largo es un episodio de un punto (resolucion de tick) que dura >= 26 semanas; los episodios
# abiertos al final de la iteracion solo cuentan si ya duraban >= 26 semanas (la misma condicion).
# Por plan: P(>= 1 positivo en ese punto mientras el episodio esta activo) =
#   1 - producto, sobre las rondas con tick en [inicio, fin) en las que se muestrea el punto, de (1 - p_i,r),
# con p_i,r la probabilidad de deteccion del propio punto (diluida si va en una muestra compuesta).
# Un punto que el plan nunca muestrea tiene probabilidad 0. Se usan todas las semanas (1-104).

LONG_TICKS <- 26L * WEEK_TICKS
LONG_GRID  <- seq(4L, N_WEEKS, 4L)          # semanas desde el inicio para la curva de tiempo hasta el primer positivo

long_episodes <- function(ep_all, scenario, seed) {
  if (is.null(ep_all)) return(NULL)
  sc <- scenario; sd <- seed
  ep_all[scenario == sc & rep_seed == sd & (end_tick - start_tick) >= LONG_TICKS,
         .(i, start_tick, end_tick, censored)]
}

# E: eventos de los planes (plan, tick, pair); lp: (pair, i, ppos); le: episodios largos; plans: ids ordenados.
long_detection <- function(E, lp, le, plans, grid = LONG_GRID) {
  R <- E[, .(plan, tick, pair)][lp, on = "pair", allow.cartesian = TRUE, nomatch = NULL]
  np <- 1000L                                 # > numero de puntos: clave (plan, punto)
  R[, `:=`(gid = plan * np + i, lnq = log1p(-ppos))]
  ci <- cum_index(R[, .(plan = gid, tick, lnq)])
  q <- CJ(plan = plans, e = seq_len(nrow(le)))
  q[, `:=`(gid = plan * np + le$i[e], a = le$start_tick[e], b = le$end_tick[e])]
  q[, det := 1 - exp(cum_query(ci, gid, a, b))]
  out <- q[, .(n_long = .N, sum_det = sum(det)), by = plan]
  risk <- vapply(grid, function(t) sum(!le$censored | le$start_tick + t * WEEK_TICKS <= TICK_END), 0)
  cs <- vapply(grid, function(t) {
    ar <- !le$censored[q$e] | q$a + t * WEEK_TICKS <= TICK_END
    f <- 1 - exp(cum_query(ci, q$gid, q$a, pmin(q$a + t * WEEK_TICKS, q$b)))
    rowsum(f * ar, q$plan, reorder = TRUE)[, 1]
  }, numeric(length(plans)))
  list(agg = out, curve = matrix(cs, ncol = length(grid)), risk = risk, plans = plans)
}
