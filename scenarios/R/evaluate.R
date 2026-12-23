# Evaluacion de los planes compilados sobre las iteraciones simuladas.
#
# Por semilla: (1) valores de cada par (estructura, instantanea) que usan los planes: exactos para las
# estructuras fijas y media de Monte Carlo sobre N_DRAWS sorteos para las aleatorias; (2) agregacion por plan
# del SP y de las metricas de deteccion sobre las rondas del plan, en la ventana principal (semanas 53-104)
# y en todas las semanas (sensibilidad). Despues se agrupan los resultados de todas las semillas (summarise_plans).


# Preparacion independiente de la semilla: pares (estructura, instantanea) y la tabla larga de sus puntos.
prepare_eval <- function(cp, U) {
  ev <- cp$events
  pairs <- unique(ev[, .(struct, k)])
  setorder(pairs, struct, k)
  pairs[, pair := .I]
  ev[pairs, pair := i.pair, on = .(struct, k)]
  ev[, tick := SNAPS$tick[k]][, main := week >= min(WINDOW_MAIN)]
  st <- struct_effort(cp)
  # estructuras fijas: una fila por (par, unidad, punto)
  det_s <- st[kind == "det", struct]
  du <- rbindlist(lapply(det_s, function(s) {
    u <- cp$units[[s]]
    data.table(struct = s, unit = rep(seq_along(u), lengths(u)), i = unlist(u), size = rep(lengths(u), lengths(u)))
  }))
  dp <- pairs[struct %in% det_s]
  L <- dp[du, on = "struct", allow.cartesian = TRUE, nomatch = NULL]
  setorder(L, pair, unit)
  L[, ugid := rleid(pair, unit)]
  L[, `:=`(zone = U$zone[i], div = fifelse(st$comp[struct] == "comp_dil", size, 1L))]
  units_tab <- L[, .(pair = pair[1], zone = zone[1]), by = ugid]
  list(events = ev, pairs = pairs, L = L, units = units_tab, structs = st, plans = cp$plans,
       n_units_pair = units_tab[, .N, by = pair])
}

# ---------------------------------------------------------------------------------- valores por par
# Columnas por par: ex_frac = E[x / s]; p_zero; p_neg (solo donde la zona 1 esta contaminada);
# nq1 = P(ninguna positiva en zona 1); nqany = P(ninguna positiva); n_units; exz_z (E[x_z / s_z] dado s_z > 0)
# y has_z (P(s_z > 0)) para z = 1..3.
round_values <- function(u, unit_round, unit_zone, n_rounds, y, z1any_r, need_neg = TRUE) {
  s  <- tabulate(unit_round, n_rounds)
  lu <- pmax(log1p(-u), LOG_FLOOR * 10)
  sum_u  <- rowsum_n(u, unit_round, n_rounds)
  p_zero <- exp(rowsum_n(lu, unit_round, n_rounds))
  nq1 <- exp(rowsum_n(lu * (unit_zone == 1L), unit_round, n_rounds))
  out <- data.table(ex_frac = ifelse(s > 0, sum_u / s, 0), p_zero = p_zero, nq1 = nq1, nqany = p_zero, n_units = s)
  for (z in 1:3) {
    sz <- tabulate(unit_round[unit_zone == z], n_rounds)
    ez <- rowsum_n(u * (unit_zone == z), unit_round, n_rounds)
    set(out, j = paste0("exz_", z), value = ifelse(sz > 0, ez / pmax(sz, 1), 0))
    set(out, j = paste0("has_", z), value = as.numeric(sz > 0))
  }
  pn <- numeric(n_rounds)
  if (need_neg) {
    w <- which(z1any_r & s > 0)
    if (length(w)) {
      # unidades ordenadas por ronda: u se separa por ronda en las rondas que necesitan la distribucion exacta
      sel <- unit_round %in% w
      ul <- split(u[sel], factor(unit_round[sel], levels = w))
      pn[w] <- p_sp_negative(ul, y[w], 109)
    }
  }
  out[, p_neg := pn][]
}
# Sumas de x por grupo entero g en 1..n (los grupos ausentes de g valen 0).
rowsum_n <- function(x, g, n) {
  r <- numeric(n)
  v <- data.table(g = g, x = x)[, .(s = sum(x)), by = g]
  r[v$g] <- v$s
  r
}

pair_values_det <- function(pe, conc, U, y, z1any, poi) {
  L <- pe$L
  p <- detect_p(conc[cbind(L$k, L$i)], U$threshold[L$i], L$div)
  lu <- pmax(log1p(-p), LOG_FLOOR * 10)
  ul <- rowsum_n(lu, L$ugid, nrow(pe$units))
  u <- 1 - exp(ul)
  np <- nrow(pe$pairs)
  rv <- round_values(u, pe$units$pair, pe$units$zone, np, y[pe$pairs$k], z1any[pe$pairs$k])
  rv[, pair := pe$pairs$pair]
  det_pairs <- unique(L$pair)
  rv <- rv[pair %in% det_pairs]
  # probabilidad de positivo por punto en los puntos con episodios largos
  lp <- if (length(poi)) L[i %in% poi, .(pair, i, ppos = p[L$i %in% poi])] else NULL
  list(values = rv, lp = lp)
}

# Estructuras aleatorias: N_DRAWS sorteos por semilla; los valores se promedian sobre los sorteos.
draw_points <- function(family, n, nrow_draws, U) {
  # primeros n elementos de una permutacion aleatoria independiente de `pool` para cada fila
  perm_rows <- function(pool, n) {
    m <- length(pool)
    o <- order(rep(seq_len(nrow_draws), each = m) + runif(nrow_draws * m), method = "radix")
    matrix(pool[o - (rep(seq_len(nrow_draws), each = m) - 1L) * m], nrow_draws, m, byrow = TRUE)[, seq_len(n), drop = FALSE]
  }
  if (family == "RAND") return(perm_rows(U$idx, n))
  a <- zprop_alloc(n, table(U$zone))
  do.call(cbind, lapply(names(a)[a > 0], function(z) perm_rows(U[zone == as.integer(z), idx], a[[z]])))
}

pair_values_rand <- function(pe, conc, U, y, z1any, poi) {
  st <- pe$structs[kind == "rand"]
  if (!nrow(st)) return(list(values = NULL, lp = NULL))
  res <- lapply(seq_len(nrow(st)), function(j) {
    s <- st[j]
    pr <- pe$pairs[struct == s$struct]
    nd <- nrow(pr) * N_DRAWS
    # N_DRAWS sorteos por semilla, compartidos por las instantaneas de la estructura (los valores por ronda son
    # esperanzas sobre los sorteos; el error de Monte Carlo esta correlacionado entre rondas de una semilla)
    pts <- draw_points(s$family, s$n, N_DRAWS, U)[rep(seq_len(N_DRAWS), times = nrow(pr)), , drop = FALSE]
    rd_k <- rep(pr$k, each = N_DRAWS)
    D <- data.table(rd = rep(seq_len(nd), ncol(pts)), pos = rep(seq_len(ncol(pts)), each = nd), i = as.vector(pts))
    D[, zone := U$zone[i]]
    if (s$comp == "none") {
      D[, `:=`(unit = pos, size = 1L)]
    } else {
      setorder(D, rd, pos)
      D[, unit := fifelse(zone == 1L, pos, 1000L * zone + (rowid(rd, zone) - 1L) %/% COMP_MAX)]
      D[, size := .N, by = .(rd, unit)]
    }
    setorder(D, rd, unit)
    D[, ugid := rleid(rd, unit)]
    div <- if (s$comp == "comp_dil") D$size else 1L
    p <- detect_p(conc[cbind(rd_k[D$rd], D$i)], U$threshold[D$i], div)
    lu <- pmax(log1p(-p), LOG_FLOOR * 10)
    ut <- D[, .(rd = rd[1], zone = zone[1]), by = ugid]
    u <- 1 - exp(rowsum_n(lu, D$ugid, nrow(ut)))
    rv <- round_values(u, ut$rd, ut$zone, nd, y[rd_k], z1any[rd_k])
    rv[, pair := rep(pr$pair, each = N_DRAWS)]
    # media sobre los sorteos; fracciones por zona condicionadas a s_z > 0
    for (z in 1:3) set(rv, j = paste0("exz_", z), value = rv[[paste0("exz_", z)]] * rv[[paste0("has_", z)]])
    agg <- rv[, lapply(.SD, mean), by = pair]
    for (z in 1:3) set(agg, j = paste0("exz_", z), value = ifelse(agg[[paste0("has_", z)]] > 0,
                                                              agg[[paste0("exz_", z)]] / agg[[paste0("has_", z)]], 0))
    lp <- NULL
    if (length(poi)) {
      hit <- D$i %in% poi
      lp <- data.table(pair = rep(pr$pair, each = N_DRAWS)[D$rd[hit]], i = D$i[hit], ppos = p[hit])[
        , .(ppos = sum(ppos) / N_DRAWS), by = .(pair, i)]
    }
    list(values = agg, lp = lp)
  })
  list(values = rbindlist(lapply(res, `[[`, "values")), lp = rbindlist(lapply(res, `[[`, "lp")))
}

# ---------------------------------------------------------------------------------- por semilla
evaluate_seed <- function(scenario, seed, pe, U, curves = TRUE, long = TRUE, episodes_all = NULL) {
  t0 <- proc.time()[["elapsed"]]
  set.seed(seed * 7L + match(scenario, c("base", ROBUST_SCENARIOS)))  # sorteos de Monte Carlo de los planes aleatorios
  conc <- load_seed(scenario, seed, nrow(U))
  cont <- contaminated(conc, U$threshold)
  y  <- rowSums(cont)
  yz <- sapply(1:3, function(z) rowSums(cont[, U$zone == z, drop = FALSE]))
  nz <- tabulate(U$zone, 3)
  z1any <- yz[, 1] > 0
  # episodios largos de esta iteracion (puntos de interes)
  le <- if (long) long_episodes(episodes_all, scenario, seed) else NULL
  poi <- if (!is.null(le) && nrow(le)) unique(le$i) else integer(0)

  dv <- pair_values_det(pe, conc, U, y, z1any, poi)
  rv <- pair_values_rand(pe, conc, U, y, z1any, poi)
  V <- rbind(dv$values, rv$values, use.names = TRUE)
  setkey(V, pair)
  E <- pe$events[, .(plan, week, k, tick, main, pair)]
  E <- cbind(E, V[match(E$pair, V$pair), !"pair"])
  E[, `:=`(y = y[k], z1 = z1any[k])]
  E[, sp := (ex_frac - y / nrow(U)) * 100]
  for (z in 1:3) set(E, j = paste0("spz_", z), value = (E[[paste0("exz_", z)]] - yz[E$k, z] / nz[z]) * 100)

  # agregados de SP y esfuerzo, ventana principal y todas las semanas
  agg_fun <- function(d) d[, .(
    n_rounds = .N, swabs = sum(swabs), units = sum(n_units),
    n_y = sum(y > 0), sum_sp_y = sum(sp[y > 0]), sum_sp_all = sum(sp),
    n_z1 = sum(z1), sum_pneg_z1 = sum(p_neg[z1]), sum_pzero_z1 = sum(p_zero[z1]),
    w_z1 = sum(has_1[y > 0]), sum_spz1 = sum((has_1 * spz_1)[y > 0]),
    w_z2 = sum(has_2[y > 0]), sum_spz2 = sum((has_2 * spz_2)[y > 0]),
    w_z3 = sum(has_3[y > 0]), sum_spz3 = sum((has_3 * spz_3)[y > 0])), by = plan]
  E[, swabs := pe$structs$swabs[pe$pairs$struct[pair]]]
  A <- rbind(cbind(window = "main", agg_fun(E[main == TRUE])), cbind(window = "all", agg_fun(E)))

  # episodios de zona 1
  ep <- z1_point_episodes(cont, U)
  ci1 <- cum_index(E[, .(plan, tick, lnq = log(nq1))])
  cia <- cum_index(E[, .(plan, tick, lnq = log(nqany))])
  plans <- sort(unique(E$plan))
  D <- rbindlist(lapply(c("main", "all"), function(w) {
    epw <- ep[!censored & (w == "all" | start_week >= min(WINDOW_MAIN))]
    d <- episode_detection(ci1, cia, plans, epw)
    if (!nrow(d)) return(data.table(plan = plans, window = w, n_ep = 0L, sum_det4 = 0, sum_ind = 0))
    d[, .(window = w, n_ep = .N, sum_det4 = sum(det4), sum_ind = sum(ind)), by = plan]
  }), use.names = TRUE)
  A <- D[A, on = .(window, plan)]
  A[, `:=`(scenario = scenario, seed = seed)]

  C <- NULL
  if (curves) {
    epm <- ep[start_week >= min(WINDOW_MAIN)]
    cc <- ttd_curve(ci1, plans, epm)
    C <- list(sum = cc$sum, risk = cc$risk, plans = plans)
  }
  LE <- if (long && length(poi)) long_detection(E, rbind(dv$lp, rv$lp), le, plans) else NULL
  list(agg = A, curve = C, long = LE, n_ep = nrow(ep), elapsed = proc.time()[["elapsed"]] - t0)
}

# ---------------------------------------------------------------------------------- entre semillas
# Agrupa los agregados por semilla. Incertidumbre: percentiles 2.5-97.5 de un bootstrap de semillas (B replicas).
summarise_plans <- function(A, B = 500L, by = c("plan", "window", "scenario")) {
  A <- copy(A)
  A[, mean_sp_y := fifelse(n_y > 0, sum_sp_y / n_y, NA_real_)]
  seeds <- sort(unique(A$seed))
  # pesos del bootstrap: W[s, b] = veces que sale la semilla s en la replica b
  W <- sapply(seq_len(B), function(b) tabulate(sample.int(length(seeds), replace = TRUE), length(seeds)))
  ratio_ci <- function(num, den, sd) {
    m <- match(sd, seeds)
    v <- drop(crossprod(num, W[m, , drop = FALSE])) / drop(crossprod(den, W[m, , drop = FALSE]))
    quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  }
  A[, {
    n_seed <- .N
    ci_neg <- ratio_ci(sum_pneg_z1, n_z1, seed); ci_det <- ratio_ci(sum_det4, n_ep, seed)
    qs <- quantile(mean_sp_y, c(0.5, 0.025, 0.975), na.rm = TRUE, names = FALSE)
    .(n_seeds = n_seed,
      sp_median = qs[1], sp_lo = qs[2], sp_hi = qs[3],
      sp_pooled = sum(sum_sp_y) / sum(n_y),
      p_neg = sum(sum_pneg_z1) / sum(n_z1), p_neg_lo = ci_neg[1], p_neg_hi = ci_neg[2],
      p_zero = sum(sum_pzero_z1) / sum(n_z1),
      det4 = sum(sum_det4) / sum(n_ep), det4_lo = ci_det[1], det4_hi = ci_det[2],
      ind = sum(sum_ind) / sum(n_ep), n_ep = sum(n_ep),
      sp_z1 = sum(sum_spz1) / sum(w_z1), sp_z2 = sum(sum_spz2) / sum(w_z2), sp_z3 = sum(sum_spz3) / sum(w_z3),
      swabs_month = mean(swabs) / (n_weeks_window(window[1]) / 52 * 12),
      analyses_month = mean(units) / (n_weeks_window(window[1]) / 52 * 12))
  }, by = by]
}
n_weeks_window <- function(w) if (w == "main") length(WINDOW_MAIN) else N_WEEKS

# Admisibilidad, con los umbrales como parametros.
CRITERIA <- list(sp_min = 0, p_neg_max = 0.20, det4_min = 0.90)
admissible <- function(S, cr = CRITERIA) S[, adm := !is.na(sp_median) & sp_median >= cr$sp_min &
                                             p_neg <= cr$p_neg_max & det4 >= cr$det4_min][]

# Frontera esfuerzo-rendimiento: planes no dominados en (analyses_month menor, metrica mayor).
frontier <- function(S, metric, higher = TRUE) {
  d <- S[!is.na(get(metric))][order(analyses_month, if (higher) -get(metric) else get(metric))]
  best <- if (higher) cummax(d[[metric]]) else cummin(d[[metric]])
  keep <- c(TRUE, if (higher) d[[metric]][-1] > best[-nrow(d)] else d[[metric]][-1] < best[-nrow(d)])
  d[keep]
}
