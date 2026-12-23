# Tests de aceptacion del pipeline de R (Etapa 2): SP-T, PB-T, G-T, E-T, EP-T, LE-T, A0.
# Ejecutar desde scenarios/: Rscript R/tests/test_stage2.R
# A0 necesita el piloto de evaluacion (data/processed/states y data/raw/eval_export_pilot.csv).

suppressPackageStartupMessages(library(testthat))
source("R/load.R")
U <- load_U()
set.seed(20261103)
results <- list()
rec <- function(id, what, ok, detail = "") {
  results[[length(results) + 1L]] <<- data.table(id = id, check = what, result = if (isTRUE(ok)) "PASS" else "FAIL", detail = detail)
  cat(sprintf("[%s] %-5s %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", id, what, detail))
}
chk <- function(id, what, expr) {
  r <- tryCatch({ force(expr); TRUE }, error = function(e) conditionMessage(e))
  rec(id, what, isTRUE(r), if (isTRUE(r)) "" else r)
}

# ---------------------------------------------------------------------------------- SP-T
chk("SP-T", "known x, s, y, n (incl. y = 0, x = 0, composites, integer threshold)", {
  r <- sp_round(c(1, 1, 0, 0), y = 10, n = 100)
  expect_equal(r$sp_mean, 40); expect_equal(r$p_zero, 0); expect_equal(r$p_neg, 0)
  r <- sp_round(c(0, 0), y = 0, n = 100)                       # y = 0: SP = 0, nunca negativo
  expect_equal(r$sp_mean, 0); expect_equal(r$p_zero, 1); expect_equal(r$p_neg, 0)
  r <- sp_round(c(0, 0, 0, 0), y = 5, n = 100)                 # x = 0 seguro: SP = -5
  expect_equal(r$sp_mean, -5); expect_equal(r$p_neg, 1)
  u <- c(composite_p(c(0.9, 0.9)), 0)                          # una muestra compuesta es una unidad
  r <- sp_round(u, y = 20, n = 100)
  expect_equal(r$sp_mean, (0.99 / 2 - 0.2) * 100)
  expect_equal(r$p_neg, 0.01)                                  # x < 0.4  <=>  x = 0
  r <- sp_round(c(0.5, 0.5, 0.5, 0.5), y = 50, n = 100)        # c = 2: P(x <= 1)
  expect_equal(r$p_neg, 5 / 16)
})

# ---------------------------------------------------------------------------------- PB-T
chk("PB-T", "exact P(x = 0), P(SP < 0) and pmf vs 1e5 simulations", {
  p <- runif(20, 0, 0.6); y <- 30; n <- 109; nsim <- 1e5
  x <- colSums(matrix(runif(20 * nsim), 20) < p)
  r <- sp_round(p, y, n)
  se <- function(q) sqrt(q * (1 - q) / nsim)
  pz <- mean(x == 0); pn <- mean(x / 20 < y / n)
  expect_lt(abs(pz - r$p_zero), 4 * se(r$p_zero) + 1e-12)
  expect_lt(abs(pn - r$p_neg), 4 * se(r$p_neg) + 1e-12)
  pmf <- poibin_pmf(matrix(p, 1))[1, ]
  emp <- tabulate(x + 1L, 21) / nsim
  expect_lt(max(abs(emp - pmf) / sqrt(pmf * (1 - pmf) / nsim + 1e-12)), 5)
  expect_equal(sum(pmf), 1)
})

# ---------------------------------------------------------------------------------- G-T
chk("G-T", "greedy vs exhaustive on small instances; G-Z1 constraint", {
  for (rep in 1:20) {
    Pm <- matrix(runif(40 * 8) * (runif(40 * 8) < 0.3), 40, 8)
    g <- greedy_order(Pm, 3)
    best <- max(combn(8, 3, function(S) coverage(Pm, S)))
    expect_gte(coverage(Pm, g), (1 - exp(-1)) * best - 1e-12)
    expect_gte(coverage(Pm, g[1:1]), max(vapply(1:8, function(j) coverage(Pm, j), 0)) - 1e-12)  # primer paso optimo
  }
  z1 <- U$zone == 1L
  Pm <- matrix(runif(200 * 109) * (runif(200 * 109) < 0.2), 200, 109)
  for (n in NS) {
    o <- greedy_z1(Pm, n, z1)
    expect_gte(sum(z1[o[1:n]]), ceiling(n / 2))
    if (!anyNA(o)) expect_gte(sum(z1[o[(n + 1):(2 * n)]]), ceiling(n / 2))
    expect_equal(anyNA(o), 2 * ceiling(n / 2) > sum(z1))       # rotacion imposible solo si la zona 1 es demasiado pequena
    expect_equal(anyDuplicated(o[!is.na(o)]), 0L)
  }
})

# ---------------------------------------------------------------------------------- E-T
fake_rk <- function() {
  Pm <- matrix(runif(300 * 109) * (runif(300 * 109) < 0.2), 300, 109)
  bm <- list(`G-LIBRE` = greedy_order(Pm, 80), `G-Z1` = setNames(lapply(NS, function(n) greedy_z1(Pm, n, U$zone == 1L)), NS),
             CLUST = sample(109), risk = colMeans(Pm))
  list(by_moment = list(PRE = bm, H4 = bm, END = bm))
}
chk("E-T", "plans: sponges and analyses as specified; no zone-1 composite; rotation; FDA covers zone 1 monthly", {
  rk <- fake_rk()
  cp <- compile_plans(rk, U)
  st <- struct_effort(cp)
  pl <- cp$plans[feasible == TRUE]
  ev <- cp$events
  # esponjas por evento = n en los planes basados en clasificaciones
  rp <- pl[family %in% c("G-LIBRE", "G-Z1", "CLUST", "ZPROP", "RAND")]
  sw <- ev[plan %in% rp$plan, .(sw = unique(st$swabs[struct])), by = plan]
  expect_equal(sw$sw, rp$n[match(sw$plan, rp$plan)])
  # unidades: compuestas solo en zonas 2-3, de una sola zona, <= 5 esponjas; analisis = Z1 + ceil(Z2/5) + ceil(Z3/5)
  for (s in which(st$kind == "det")) {
    u <- cp$units[[s]]
    zs <- lapply(u, function(v) unique(U$zone[v]))
    expect_true(all(lengths(zs) == 1L))
    expect_true(all(lengths(u) <= COMP_MAX))
    expect_true(all(lengths(u)[unlist(zs) == 1L] == 1L))
    if (st$comp[s] != "none") {
      z <- U$zone[unlist(u)]
      expect_equal(length(u), sum(z == 1) + ceiling(sum(z == 2) / 5) + ceiling(sum(z == 3) / 5))
    }
  }
  # eventos por frecuencia (104 semanas) y reglas de dias
  ne <- ev[, .N, by = plan][pl, on = "plan"]
  expect_true(all(ne[freq == "monthly", N] == 26L)); expect_true(all(ne[freq == "fortnightly", N] == 52L))
  expect_true(all(ne[freq == "weekly", N] == 104L)); expect_true(all(ne[freq == "twice", N] == 208L))
  expect_true(all(ev[plan %in% pl[day == "Mon", plan], day] == 1L))
  # rotacion: dos eventos consecutivos usan 2n puntos distintos (puestos 1..2n)
  for (p in pl[rotation == "rotating" & comp == "none" & freq == "weekly" & day == "Mon", plan][1:20]) {
    e2 <- ev[plan == p][1:2]
    pts <- unlist(cp$units[e2$struct])
    expect_equal(length(unique(pts)), 2L * pl[plan == p, n])
  }
  # FDA: cada 4 semanas consecutivas cubren todos los puntos de zona 1; H4; 13 o 18 esponjas
  pf <- pl[family == "FDA" & day == "Mon", plan]
  ef <- ev[plan == pf]
  for (w0 in 1:101) {
    pts <- unlist(cp$units[ef[week %in% w0:(w0 + 3), struct]])
    expect_true(all(U[zone == 1L, idx] %in% pts))
  }
  expect_true(all(st$swabs[ef$struct] %in% c(13L, 18L))); expect_true(all(ef$k == snap_k(ef$week, ef$day, 2L)))
  # FDA-END (D03): los mismos puntos que FDA en cada evento, instantanea END (indice k 3)
  pfe <- pl[family == "FDA-END" & day == "Mon", plan]
  efe <- ev[plan == pfe]
  expect_equal(nrow(efe), nrow(ef))
  expect_equal(lapply(cp$units[efe$struct], unlist), lapply(cp$units[ef$struct], unlist))
  expect_true(all(efe$k == snap_k(efe$week, efe$day, 3L)))
  pm <- pl[family == "MIN-ES" & day == "Mon", plan]
  em <- ev[plan == pm]
  expect_equal(nrow(em), 8L); expect_equal(st$swabs[em$struct[1]], 24L)
  expect_true(all(em$k == snap_k(em$week, em$day, 4L)))
  expect_false(any(U$operator[unlist(cp$units[em$struct[1]])]))
  # en las estructuras aleatorias nunca hay compuestas con zona 1: se comprueba en pair_values_rand (codigo de unidad)
})

# ---------------------------------------------------------------------------------- EP-T
chk("EP-T", "zone-1 (point) episodes, censoring and proportion detected within 4 weeks", {
  z <- logical(N_SNAP)
  setz <- function(w, d = 1L, m = 2L) z[snap_k(w, d, m)] <<- TRUE
  for (w in 10:12) setz(w)          # episodio 1: semanas 10-12 (3 semanas, cerrado)
  for (w in 14:30) setz(w, 3L)      # episodio 2: semanas 14-30 (hueco de una semana), empieza en miercoles
  for (w in 103:104) setz(w)        # episodio 3: abierto, 2 semanas observadas -> censurado
  ep <- z1_episodes(z)
  expect_equal(nrow(ep), 3L)
  expect_equal(ep$start_tick, unname(c(snap_tick(10L, 1L, 2L), snap_tick(14L, 3L, 2L), snap_tick(103L, 1L, 2L))))
  expect_equal(ep$end_tick, c(168L * 12L, 168L * 30L, TICK_END))
  expect_equal(ep$censored, c(FALSE, FALSE, TRUE))
  # plan 1: rondas semanales los lunes en H4 con P(positivo en z1) = 0.5; plan 2: ninguna en la ventana
  rounds <- data.table(plan = 1L, tick = unname(snap_tick(1:104, 1L, 2L)), lnq = log(0.5))
  rounds <- rbind(rounds, data.table(plan = 2L, tick = unname(snap_tick(c(1L, 50L), 1L, 2L)), lnq = log(0.5)))
  ci <- cum_index(rounds)
  d <- episode_detection(ci, ci, 1:2, ep[censored == FALSE])
  # episodio 1 (3 semanas): rondas en las semanas 10, 11, 12 -> 1 - 0.5^3; el episodio 2 empieza el miercoles
  # de la semana 14: las rondas de los lunes de las semanas 15-18 caen en [inicio, inicio + 4 sem) -> 1 - 0.5^4
  expect_equal(d[plan == 1L, det4], c(1 - 0.5^3, 1 - 0.5^4))
  expect_equal(d[plan == 2L, det4], c(0, 0))
  expect_equal(d[plan == 1L, ind], c(1 - 0.5^3, 1 - 0.5^16))   # lunes de las semanas 15-30 antes del final
  # episodios por punto: una serie por punto de equipo de zona 1, sin los operarios
  cont <- matrix(FALSE, N_SNAP, nrow(U)); z1e <- U[zone == 1L & !operator, idx]; op <- U[operator == TRUE, idx]
  cont[, z1e[1]] <- z; cont[snap_k(60L, 1L, 2L), z1e[2]] <- TRUE; cont[, op[1]] <- TRUE
  pe_ <- z1_point_episodes(cont, U)
  expect_equal(nrow(pe_), 4L); expect_setequal(unique(pe_$i), z1e[1:2])
  cc <- ttd_curve(ci, 1:2, ep[censored == FALSE], weeks = 1:3)
  expect_equal(cc$sum[1, ], c(0.5 + 0.5, 0.75 + 0.75, 0.875 + 0.875))
})

# ---------------------------------------------------------------------------------- LE-T
chk("LE-T", "long episodes: known durations, open at end, unsampled point", {
  le <- data.table(i = c(1L, 2L, 3L, 1L), start_tick = c(0L, 168L * 70L, 0L, 168L * 50L),
                   end_tick = c(168L * 30L, TICK_END, 168L * 40L, 168L * 60L), censored = c(FALSE, TRUE, FALSE, FALSE))
  le <- le[(end_tick - start_tick) >= LONG_TICKS]           # el episodio de 10 semanas no es largo
  expect_equal(nrow(le), 3L)
  # un plan, rondas semanales; puntos 1 y 2 muestreados con p = 0.2 y 0.5; el punto 3 nunca se muestrea
  E <- data.table(plan = 1L, tick = unname(snap_tick(1:104, 1L, 2L)), pair = 1:104)
  lp <- rbind(data.table(pair = 1:104, i = 1L, ppos = 0.2), data.table(pair = 1:104, i = 2L, ppos = 0.5))
  r <- long_detection(E, lp, le, 1L)
  exp_det <- c(1 - 0.8^30, 1 - 0.5^34, 0)                     # semanas 1-30; semanas 71-104; nunca
  expect_equal(r$agg$sum_det, sum(exp_det))
  expect_equal(r$agg$n_long, 3L)
})

# ---------------------------------------------------------------------------------- A0
a0 <- function() {
  tab <- file.path(P$raw, "eval_export_pilot.csv")
  if (!file.exists(tab)) return(rec("A0", "detect() vs virtual sampling", FALSE, "evaluation pilot not available"))
  raw <- readLines(tab); hi <- grep('^"\\[run number\\]"', raw)[1]
  bs <- fread(text = paste(raw[hi:length(raw)], collapse = "\n"))
  idx <- run_index()[set == "eval"]
  seeds <- intersect(bs$`local-seed`, idx$seed)
  if (!length(seeds)) return(rec("A0", "detect() vs virtual sampling", FALSE, "no evaluation pilot runs ingested yet"))
  res <- rbindlist(lapply(seeds, function(s) {
    rows <- validation_expectation(load_seed("base", s, nrow(U)), U)
    b <- bs[`local-seed` == s]
    st <- rows[, .(n = .N, e = sum(p), v = sum(p * (1 - p)), lo = sum(p == 1), hi = sum(p > 0)), by = .(floor, real_zone, cstate)]
    st[, obs := mapply(function(f, z, c, n) round(n * b[[sprintf(if (f) "val-floor-prev %d %d" else "val-prev %d %d", z, c)]] / 100),
                       floor, real_zone, cstate, n)]
    st[, seed := s][]
  }))
  bound_ok <- res[, all(obs >= lo & obs <= hi)]
  zt <- res[, .(z = (sum(obs) - sum(e)) / sqrt(sum(v)), obs = sum(obs), e = sum(e)), by = .(floor, real_zone, cstate)]
  rec("A0", "virtual-sampling positives within [#p=1, #p>0] for every seed and stratum", bound_ok,
      sprintf("%d seeds, %d strata", uniqueN(res$seed), nrow(zt)))
  rec("A0", "positives compatible with sum(p) (|z| < 4 per stratum, pooled over seeds)", zt[, all(abs(z) < 4 | !is.finite(z))],
      paste(zt[, sprintf("%s z%d c%d: obs %d exp %.1f", fifelse(floor, "floor", "agent"), real_zone, cstate, obs, e)], collapse = "; "))
  fwrite(zt, file.path(P$tables, "stage2_A0_strata.csv"))
}
a0()

out <- rbindlist(results)
dir.create(P$tables, recursive = TRUE, showWarnings = FALSE)
fwrite(out, file.path(P$tables, "stage2_tests.csv"))
cat(sprintf("\n%d/%d PASS\n", sum(out$result == "PASS"), nrow(out)))
