# Robustez y convergencia de las metricas del criterio (Etapa 2).
#
# Las clasificaciones no se reentrenan: los planes compilados con las semillas de entrenamiento base se
# evaluan en las 8 perturbaciones de un factor cada vez (semillas pareadas). Un plan es robusto si es
# admisible en el escenario base y en las 8 perturbaciones.

robustness_table <- function(S, cr = CRITERIA) {
  S <- admissible(copy(S), cr)
  w <- dcast(S, plan ~ scenario, value.var = "adm")
  sc <- intersect(ROBUST_SCENARIOS, names(w))
  w[, n_fail := rowSums(!as.matrix(.SD)), .SDcols = sc]
  w[, robust := base & n_fail == 0L]
  w[, failing := apply(!as.matrix(.SD), 1, function(f) paste(sc[f], collapse = ", ")), .SDcols = sc]
  w[]
}

# Convergencia: para N semillas extraidas con reemplazo de las del piloto, la dispersion bootstrap de cada
# metrica del criterio; se ajusta SE(N) ~ sigma / sqrt(N) y se invierte para hallar el N con semiamplitud
# al 95 % por debajo de `target`. Tambien indica con que frecuencia la decision de admisibilidad con N
# coincide con la decision con todas las semillas del piloto.
convergence <- function(A, plans, Ns = c(10L, 20L, 30L, 40L, 50L), B = 400L, cr = CRITERIA,
                        target = c(sp = 1, p_neg = 0.02, det4 = 0.02)) {
  A <- A[plan %in% plans & window == "main"]
  A[, mean_sp_y := fifelse(n_y > 0, sum_sp_y / n_y, NA_real_)]
  seeds <- sort(unique(A$seed))
  full <- A[, .(sp = median(mean_sp_y, na.rm = TRUE), p_neg = sum(sum_pneg_z1) / sum(n_z1),
                det4 = sum(sum_det4) / sum(n_ep)), by = plan]
  full[, adm := sp >= cr$sp_min & p_neg <= cr$p_neg_max & det4 >= cr$det4_min]
  setkey(A, plan, seed)
  res <- rbindlist(lapply(Ns, function(N) {
    rbindlist(lapply(seq_len(B), function(b) {
      s <- sample(seeds, N, replace = TRUE)
      A[CJ(plan = plans, seed = s, sorted = FALSE), on = .(plan, seed), allow.cartesian = TRUE][
        , .(N = N, b = b, sp = median(mean_sp_y, na.rm = TRUE), p_neg = sum(sum_pneg_z1) / sum(n_z1),
            det4 = sum(sum_det4) / sum(n_ep)), by = plan]
    }))
  }))
  res <- full[, .(plan, adm_full = adm)][res, on = "plan"]
  res[, adm := sp >= cr$sp_min & p_neg <= cr$p_neg_max & det4 >= cr$det4_min]
  se <- res[, .(se_sp = sd(sp, na.rm = TRUE), se_p_neg = sd(p_neg, na.rm = TRUE), se_det4 = sd(det4, na.rm = TRUE),
                agree = mean(adm == adm_full, na.rm = TRUE)), by = .(plan, N)]
  # sigma = SE * sqrt(N) (mediana sobre N), N necesario = (1.96 sigma / target)^2
  need <- se[, .(sigma_sp = median(se_sp * sqrt(N), na.rm = TRUE), sigma_p_neg = median(se_p_neg * sqrt(N), na.rm = TRUE),
                 sigma_det4 = median(se_det4 * sqrt(N), na.rm = TRUE)), by = plan]
  need[, `:=`(N_sp = ceiling((1.96 * sigma_sp / target[["sp"]])^2),
              N_p_neg = ceiling((1.96 * sigma_p_neg / target[["p_neg"]])^2),
              N_det4 = ceiling((1.96 * sigma_det4 / target[["det4"]])^2))]
  list(full = full, se = se, need = need)
}

# Tamano del conjunto de entrenamiento: estabilidad de las clasificaciones construidas con subconjuntos de
# las semillas de entrenamiento. Para cada tamano se reconstruyen las clasificaciones con subconjuntos
# aleatorios y se comparan con la de todas las semillas (indice de Jaccard de los n primeros puntos).
ranking_stability <- function(train_seeds, U, sizes = c(10L, 25L), reps = 3L, cores = 12L) {
  td_all <- training_data(train_seeds, U, cores = cores)
  rk_all <- build_rankings(td_all, U)
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  rbindlist(lapply(sizes, function(N) rbindlist(lapply(seq_len(reps), function(r) {
    s <- sample(train_seeds, N)
    rk <- build_rankings(training_data(s, U, cores = cores), U)
    rbindlist(lapply(names(PLAN_MOMENTS), function(m) rbindlist(lapply(c("G-LIBRE", "G-Z1", "CLUST"), function(f)
      rbindlist(lapply(NS, function(n) {
        a <- ranking_points(rk, f, m, n); b <- ranking_points(rk_all, f, m, n)
        data.table(N = N, rep = r, moment = m, ranking = f, n = n,
                   jaccard = if (is.null(a) || is.null(b)) NA_real_ else jac(a, b))
      }))))))
  }))))
}
