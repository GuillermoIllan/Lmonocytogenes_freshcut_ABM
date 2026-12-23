# Etapa 4: evaluacion completa de los candidatos de la Etapa 3 (opcion A, decidida el 6-nov-2026) con las
# 1000 semillas de evaluacion, robustez en las 8 perturbaciones x 300 semillas pareadas, planes
# seleccionados (base y robusto), reglas generales, episodios largos y las salidas finales.
# Rscript R/run_stage4.R [nucleos]    (resultados intermedios en data/processed/stage4/)

source("R/load.R")
args <- commandArgs(TRUE)
CORES <- if (length(args)) as.integer(args[1]) else 12L
OUT <- file.path(P$proc, "stage4"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
S3 <- file.path(P$proc, "stage3")
U <- load_U()
BATCH <- 100L
cached <- function(name, expr) {
  f <- file.path(OUT, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- proc.time()[["elapsed"]]; v <- force(expr)
  attr(v, "elapsed_s") <- proc.time()[["elapsed"]] - t0
  saveRDS(v, f); v
}
tab <- function(d, name) fwrite(d, file.path(P$tables, paste0("final_", name, ".csv")))

# ---- 1. importacion y comprobacion de fugas entre conjuntos (SPLIT-T)
ingest_states(min(CORES, 12L)); invisible(ingest_episodes())
idx <- run_index()
EP <- as.data.table(read_parquet(file.path(P$proc, "episodes.parquet")))
eval_seeds <- SEED_SETS$eval; rob_seeds <- SEED_SETS$robust
stopifnot(all(eval_seeds %in% idx[set == "eval", seed]),
          all(vapply(ROBUST_SCENARIOS, function(s) all(rob_seeds %in% idx[scenario == s, seed]), TRUE)),
          idx[set == "train", .N] == length(SEED_SETS$train))
split_ok <- !length(intersect(SEED_SETS$train, c(idx[set != "train", seed], eval_seeds, rob_seeds)))
cat(sprintf("runs: train %d, eval %d, robust %d; SPLIT-T %s\n", idx[set == "train", .N], idx[set == "eval", .N],
            idx[set == "robust", .N], if (split_ok) "PASS" else "FAIL"))
stopifnot(split_ok)

# ---- 2. candidatos (clasificaciones y malla de planes de la Etapa 3; opcion A)
rk <- readRDS(file.path(S3, "rankings.rds"))
cp3 <- readRDS(file.path(S3, "plans.rds"))
cand3 <- fread(file.path(P$tables, "stage3_candidates.csv"))
cp <- cached("plans", compile_plans(rk, U, grid = cp3$plans[plan_id %in% cand3$plan_id, !c("plan", "plan_id", "feasible")]))
PL <- cp$plans[feasible == TRUE]
stopifnot(setequal(PL$plan_id, cand3$plan_id))
cat(sprintf("candidates: %d plans, %d structures\n", nrow(PL), nrow(cp$structs)))

# Evaluacion por lotes de semillas (guardados), agrupando las curvas dentro de cada lote.
pool_sum <- function(r, what) {
  ok <- Filter(Negate(is.null), lapply(r, `[[`, what))
  if (!length(ok)) return(NULL)
  list(sum = Reduce(`+`, lapply(ok, function(x) if (what == "curve") x$sum else x$curve)),
       risk = Reduce(`+`, lapply(ok, `[[`, "risk")), plans = ok[[1]]$plans)
}
add_pooled <- function(a, b) if (is.null(a)) b else if (is.null(b)) a else
  list(sum = a$sum + b$sum, risk = a$risk + b$risk, plans = a$plans)
eval_batched <- function(tag, scenario, seeds, pe, curves = TRUE, long = TRUE) {
  bs <- split(seeds, ceiling(seq_along(seeds) / BATCH))
  res <- lapply(seq_along(bs), function(j) cached(sprintf("%s_b%02d", tag, j), {
    r <- parallel::mclapply(bs[[j]], function(s) evaluate_seed(scenario, s, pe, U, curves, long, EP),
                            mc.cores = CORES, mc.preschedule = FALSE)
    bad <- vapply(r, inherits, logical(1), "try-error")
    if (any(bad)) stop("evaluation failed: ", r[[which(bad)[1]]])
    list(agg = rbindlist(lapply(r, `[[`, "agg"), use.names = TRUE), curve = pool_sum(r, "curve"),
         long_agg = rbindlist(lapply(r, function(x) x$long$agg), use.names = TRUE), long = pool_sum(r, "long"),
         elapsed = vapply(r, `[[`, 0, "elapsed"))
  }))
  list(agg = rbindlist(lapply(res, `[[`, "agg"), use.names = TRUE),
       curve = Reduce(add_pooled, lapply(res, `[[`, "curve")), long = Reduce(add_pooled, lapply(res, `[[`, "long")),
       long_agg = rbindlist(lapply(res, `[[`, "long_agg"), use.names = TRUE),
       elapsed = unlist(lapply(res, `[[`, "elapsed")), wall = sum(vapply(res, function(x) attr(x, "elapsed_s") %||% NA_real_, 0)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- 3. evaluacion completa, base, 1000 semillas
pe <- prepare_eval(cp, U)
FE <- eval_batched("eval", "base", eval_seeds, pe)
S <- admissible(PL[summarise_plans(FE$agg), on = "plan"])
Sm <- S[window == "main"]; Sa <- S[window == "all"]
Sm[Sa[, .(plan, adm_all = adm, det4_all = det4)], on = "plan", `:=`(adm_all = i.adm_all, det4_all = i.det4_all)]
# La seleccion se hizo con las semillas 1-200: metricas en las 800 semillas no usadas en el cribado.
Sh <- admissible(summarise_plans(FE$agg[window == "main" & seed > eval_seeds[200]]))
Sm[Sh[, .(plan, adm_holdout = adm, det4_holdout = det4)], on = "plan", `:=`(adm_holdout = i.adm_holdout, det4_holdout = i.det4_holdout)]
tab(S, "summary")

# ---- 4. plan seleccionado: menos analisis/mes, despues menos esponjas y despues mayor SP medio
pick <- function(d) d[order(analyses_month, swabs_month, -sp_pooled)][1]
adm <- Sm[adm == TRUE][order(analyses_month, swabs_month, -sp_pooled)]
tab(adm, "admissible")
best <- pick(adm)
cat(sprintf("admissible: %d; selected plan: %s\n", nrow(adm), best$plan_id))

# ---- 5. robustez: admisibles + cerca de la frontera de det4 + fronteras + referencias, 8 x 300 semillas
fr <- rbindlist(lapply(c("det4", "p_neg", "sp_median", "ind"), function(m)
  cbind(metric = m, frontier(Sm[reference == FALSE], m, higher = m != "p_neg")[, .(plan, plan_id, analyses_month, value = get(m))])))
tab(fr, "frontier")
rob_ids <- unique(c(adm$plan_id, cand3[near_det4 == TRUE, plan_id], fr$plan_id, Sm[reference == TRUE, plan_id]))
cp_r <- cached("plans_robust", compile_plans(rk, U, grid = PL[plan_id %in% rob_ids, !c("plan", "plan_id", "feasible")]))
pe_r <- prepare_eval(cp_r, U)
RA <- rbindlist(lapply(ROBUST_SCENARIOS, function(sc) eval_batched(paste0("rob_", sc), sc, rob_seeds, pe_r, FALSE, FALSE)$agg))
SR <- admissible(cp_r$plans[, .(plan, plan_id)][summarise_plans(RA), on = "plan"])[window == "main"]
SRall <- rbind(Sm[plan_id %in% rob_ids, .(plan_id, scenario = "base", sp_median, p_neg, det4, det4_lo, adm)],
               SR[, .(plan_id, scenario, sp_median, p_neg, det4, det4_lo, adm)])
tab(SRall, "robustness_summary")
RT <- dcast(SRall, plan_id ~ scenario, value.var = "adm")
RT[, n_fail := rowSums(!as.matrix(.SD)), .SDcols = ROBUST_SCENARIOS]
RT[, failing := apply(!as.matrix(.SD), 1, function(f) paste(ROBUST_SCENARIOS[f], collapse = ", ")), .SDcols = ROBUST_SCENARIOS]
RT <- Sm[, .(plan_id, family, analyses_month, swabs_month, sp_pooled, reference)][RT, on = "plan_id"]
RT[, robust := base & n_fail == 0L]
tab(RT[order(-robust, n_fail, analyses_month)], "robustness_table")
rob_pool <- if (RT[robust == TRUE, .N]) RT[robust == TRUE] else RT[base == TRUE][n_fail == min(n_fail)]
best_r <- Sm[plan_id %in% rob_pool$plan_id][order(analyses_month, swabs_month, -sp_pooled)][1]
cat(sprintf("robust plans: %d; selected robust plan: %s\n", RT[robust == TRUE, .N], best_r$plan_id))

# ---- 6. reglas generales: rasgos de todos los planes admisibles, en la base y en cada perturbacion
traits <- function(ids) PL[plan_id %in% ids, .(moment = paste(sort(unique(moment)), collapse = "/"),
                                              freq = paste(sort(unique(freq)), collapse = "/"),
                                              min_n = min(n), days = paste(sort(unique(day)), collapse = "/"))]
Z1share <- function(ids) {   # fraccion de puntos de zona 1 en las unidades de los planes (primer bloque)
  st <- cp$events[plan %in% PL[plan_id %in% ids, plan], .(struct = struct[1]), by = plan]
  vapply(st$struct, function(s) mean(U$zone[unlist(cp$units[[s]])] == 1L), 0)
}
RULES <- rbindlist(lapply(c("base", ROBUST_SCENARIOS), function(sc) {
  ids <- SRall[scenario == sc & adm == TRUE & !grepl("^(FDA|SUL|MIN)", plan_id), plan_id]
  z <- if (length(ids)) Z1share(ids) else NA_real_
  cbind(scenario = sc, n_adm = length(ids), traits(ids), z1_share_min = min(z, na.rm = TRUE), z1_share_median = median(z, na.rm = TRUE))
}), fill = TRUE)
tab(RULES, "rules")

# ---- 7. estabilidad de los planes seleccionados al reconstruir las clasificaciones con cada mitad de las semillas de entrenamiento
half <- cached("rankings_halves", lapply(split(SEED_SETS$train, rep(1:2, each = 150)),
                                          function(s) build_rankings(training_data(s, U, cores = CORES), U)))
sel_ids <- adm[family %in% c("G-LIBRE", "G-Z1", "CLUST"), plan_id]
HV <- rbindlist(lapply(1:2, function(h) {
  cph <- compile_plans(half[[h]], U, grid = PL[plan_id %in% sel_ids, !c("plan", "plan_id", "feasible")])
  a <- eval_batched(sprintf("half%d", h), "base", eval_seeds[201:500], prepare_eval(cph, U), FALSE, FALSE)$agg
  cbind(half = h, admissible(cph$plans[, .(plan, plan_id)][summarise_plans(a[window == "main"]), on = "plan"]))
}))
tab(HV[, .(half, plan_id, sp_median, p_neg, det4, det4_lo, det4_hi, adm)], "ranking_halves")

# ---- 8. tablas de los planes seleccionados
plan_points <- function(row) {
  ev <- cp$events[plan == row$plan]
  sts <- unique(ev$struct)
  rbindlist(lapply(seq_along(sts), function(b) {
    u <- cp$units[[sts[b]]]
    if (is.null(u)) return(NULL)       # planes aleatorios: puntos sorteados en cada evento
    rbindlist(lapply(seq_along(u), function(j) U[u[[j]], .(block = b, unit = j, composite = length(u[[j]]) > 1,
                                                           point_id, zone, room, category)]))
  }))
}
SEL <- rbind(cbind(selection = "base", best), cbind(selection = "robust", best_r), fill = TRUE)
SEL <- unique(SEL, by = "plan_id")
tab(SEL[, .(selection, plan_id, family, rotation, n, freq, day, moment, comp, analyses_month, swabs_month,
            sp_median, sp_lo, sp_hi, sp_pooled, p_neg, p_neg_lo, p_neg_hi, p_zero, det4, det4_lo, det4_hi, ind,
            adm_all, det4_all, adm_holdout, det4_holdout)], "selected")
PP <- rbindlist(lapply(seq_len(nrow(SEL)), function(j) cbind(selection = SEL$selection[j], plan_id = SEL$plan_id[j], plan_points(SEL[j]))))
tab(PP, "selected_points")
tab(PP[, .(points = .N), by = .(selection, plan_id, block, zone, category)], "selected_points_by_category")

# ---- 9. episodios largos y tiempo hasta la deteccion
lc <- FE$long
LA <- FE$long_agg[, .(n_long = sum(n_long), det_long = sum(sum_det) / sum(n_long)), by = plan]
LC <- data.table(plan = rep(lc$plans, times = length(LONG_GRID)), week = rep(LONG_GRID, each = length(lc$plans)),
                 F = as.vector(lc$sum) / rep(lc$risk, each = length(lc$plans)))
LA <- LC[, .(median_weeks_to_pos = if (any(F >= 0.5)) min(week[F >= 0.5]) else NA_integer_), by = plan][LA, on = "plan"]
LA <- PL[, .(plan, plan_id)][LA, on = "plan"]
tab(LA, "long_episodes")
cv <- FE$curve
TTD <- data.table(plan = rep(cv$plans, times = length(TTD_WEEKS)), week = rep(TTD_WEEKS, each = length(cv$plans)),
                  F = as.vector(cv$sum) / rep(cv$risk, each = length(cv$plans)))
TTD <- PL[, .(plan, plan_id)][TTD, on = "plan"]
tab(TTD[plan_id %in% rob_ids], "ttd_curves")

# ---- 10. figuras
ref_lab <- Sm[reference == TRUE & day == "rot", setNames(family, plan_id)]
sel_lab <- setNames(paste0(c(base = "Selected", robust = "Selected robust")[SEL$selection], ": ", SEL$plan_id), SEL$plan_id)
star_lab <- setNames(c(base = "selected", robust = "robust")[SEL$selection], SEL$plan_id)
for (m in c("det4", "p_neg", "sp_median")) save_fig(fig_frontier(Sm, m, mark = star_lab), paste0("final_frontier_", m), h = 130)
save_fig(fig_sp_moment(Sm), "final_sp_by_moment", h = 140)
frd <- fr[metric == "det4"][order(analyses_month)]
fr_pts <- frd[round(seq(nrow(frd) * 0.3, nrow(frd), length.out = 4)), plan_id]
fr_lab <- setNames(paste("Frontier:", fr_pts), fr_pts)
labs_all <- c(ref_lab, sel_lab, fr_lab[setdiff(names(fr_lab), names(sel_lab))])
save_fig(fig_ttd(TTD, labs_all), "final_ttd", h = 140)
sul <- c(ref_lab[grepl("^(SUL|FDA)", names(ref_lab))], sel_lab)
PS <- FE$agg[window == "main" & plan %in% PL[plan_id %in% names(sul), plan]][, .(plan, seed, mean_sp_y = sum_sp_y / n_y)]
PS <- PL[, .(plan, plan_id)][PS, on = "plan"][, lab := sul[plan_id]]
save_fig(fig_sp_sullivan(PS), "final_sp_sullivan", h = 90)
LCp <- PL[, .(plan, plan_id)][LC, on = "plan"][plan_id %in% names(labs_all)][, lab := labs_all[plan_id]]
save_fig(fig_long(LCp), "final_long_episodes", h = 140)

# ---- 11. recursos
res <- list(eval = data.table(plans = nrow(PL), seeds = length(eval_seeds), cores = CORES,
                              s_per_seed_median = median(FE$elapsed), wall_s = FE$wall),
            robust = data.table(plans = nrow(cp_r$plans), runs = nrow(unique(RA[, .(scenario, seed)]))))
saveRDS(res, file.path(OUT, "resources.rds")); print(res)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_stage4.txt"))
cat("STAGE4_DONE\n")
