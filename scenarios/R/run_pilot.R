# Piloto de la Etapa 2: clasificaciones con el piloto de entrenamiento, cribado de toda la malla de planes
# con el piloto de evaluacion, robustez de los planes candidatos y de referencia, convergencia y recursos.
# Rscript R/run_pilot.R [nucleos]    (resultados intermedios en data/processed/pilot/; la robustez solo se
# calcula cuando estan importadas todas las iteraciones perturbadas; volver a ejecutar para anadirla)

source("R/load.R")
args <- commandArgs(TRUE)
CORES <- if (length(args)) as.integer(args[1]) else 20L
OUT <- file.path(P$proc, "pilot"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(P$tables, recursive = TRUE, showWarnings = FALSE)
U <- load_U()
TIMES <- list()
tic <- function() proc.time()[["elapsed"]]
cached <- function(name, expr) {
  f <- file.path(OUT, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- tic(); v <- force(expr); TIMES[[name]] <<- tic() - t0
  saveRDS(v, f); v
}
peak_rss_mb <- function() as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024

# ---- 1. importacion
ingest_states(min(CORES, 12L)); invisible(ingest_episodes())          # solo se convierten las exportaciones nuevas
idx <- run_index()
EP <- as.data.table(read_parquet(file.path(P$proc, "episodes.parquet")))
train_seeds <- idx[set == "train", seed]; eval_seeds <- idx[set == "eval", seed]
cat(sprintf("runs: train %d, eval %d, robust %d\n", length(train_seeds), length(eval_seeds), idx[set == "robust", .N]))

# ---- 2. clasificaciones (solo semillas de entrenamiento)
td <- cached("training_data", training_data(train_seeds, U, cores = CORES))
rk <- cached("rankings", build_rankings(td, U))
fwrite(rankings_table(rk, U), file.path(P$tables, "pilot_rankings.csv"))
fwrite(data.table(point_id = U$point_id, zone = U$zone, category = U$category, cluster = rk$clusters$cluster,
                  rk$clusters$features), file.path(P$tables, "pilot_clusters.csv"))

# ---- 3. planes
cp <- cached("plans", compile_plans(rk, U))
pe <- prepare_eval(cp, U)
fwrite(cp$plans, file.path(P$tables, "pilot_plan_grid.csv"))
cat(sprintf("plans: %d feasible of %d; structures %d; (structure, snapshot) pairs %d; events %d\n",
            cp$plans[, sum(feasible)], nrow(cp$plans), nrow(cp$structs), nrow(pe$pairs), nrow(pe$events)))

# ---- 4. cribado: todos los planes en el piloto de evaluacion
eval_set <- function(scenario, seeds, pe, cores, ...) {
  r <- parallel::mclapply(seeds, function(s) {
    v <- evaluate_seed(scenario, s, pe, U, episodes_all = EP, ...)
    v$rss <- peak_rss_mb(); v
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, logical(1), "try-error")
  if (any(bad)) stop("evaluation failed: ", r[[which(bad)[1]]])
  r
}
pool_curves <- function(r, what = "curve") {
  ok <- Filter(Negate(is.null), lapply(r, `[[`, what))
  if (!length(ok)) return(NULL)
  list(sum = Reduce(`+`, lapply(ok, function(x) if (what == "curve") x$sum else x$curve)),
       risk = Reduce(`+`, lapply(ok, `[[`, "risk")), plans = ok[[1]]$plans)
}
scr <- cached("screen_eval", {
  t0 <- tic()
  r <- eval_set("base", eval_seeds, pe, CORES)
  saveRDS(r, file.path(OUT, "screen_eval_raw.rds"))
  list(agg = rbindlist(lapply(r, `[[`, "agg"), use.names = TRUE), curve = pool_curves(r, "curve"),
       long_agg = rbindlist(lapply(seq_along(r), function(j) if (!is.null(r[[j]]$long)) cbind(seed = eval_seeds[j], r[[j]]$long$agg)), use.names = TRUE),
       long_curve = pool_curves(r, "long"),
       elapsed_seed = vapply(r, `[[`, 0, "elapsed"), rss = vapply(r, `[[`, 0, "rss"),
       n_ep = vapply(r, `[[`, 0L, "n_ep"), wall = tic() - t0, cores = CORES)
})
PL <- cp$plans[feasible == TRUE]
S <- summarise_plans(scr$agg)
S <- PL[S, on = "plan"]
S <- admissible(S)
fwrite(S, file.path(P$tables, "pilot_screen_summary.csv"))
Sm <- S[window == "main"]

# ---- 5. frontera y candidatos (a menos del 10 % de la frontera en alguna metrica)
best_at <- function(d, metric, higher) {   # mejor valor de la metrica alcanzable con un esfuerzo <= el del plan
  o <- order(d$analyses_month); v <- d[[metric]][o]
  b <- if (higher) cummax(ifelse(is.na(v), -Inf, v)) else cummin(ifelse(is.na(v), Inf, v))
  b[match(seq_len(nrow(d)), o)]
}
G <- Sm[reference == FALSE]
G[, `:=`(b_det4 = best_at(G, "det4", TRUE), b_neg = best_at(G, "p_neg", FALSE), b_sp = best_at(G, "sp_median", TRUE),
         b_ind = best_at(G, "ind", TRUE))]
G[, near := det4 >= 0.9 * b_det4 | p_neg <= b_neg + 0.10 * (1 - b_neg) | sp_median >= b_sp - 0.10 * abs(b_sp) | ind >= 0.9 * b_ind]
G[, near_det4 := det4 >= 0.9 * b_det4]
fr <- rbindlist(lapply(c("det4", "p_neg", "sp_median", "ind"), function(m)
  cbind(metric = m, frontier(G, m, higher = m != "p_neg")[, .(plan, plan_id, analyses_month, value = get(m))])))
fwrite(fr, file.path(P$tables, "pilot_frontier.csv"))
adm <- Sm[adm == TRUE][order(analyses_month, swabs_month, -sp_median)]
fwrite(adm, file.path(P$tables, "pilot_admissible.csv"))
cand <- unique(c(fr$plan, adm$plan[seq_len(min(50, nrow(adm)))], Sm[reference == TRUE, plan]))
cat(sprintf("admissible plans: %d; frontier plans: %d; near-frontier: %d (det4 only: %d); robustness set: %d\n",
            nrow(adm), uniqueN(fr$plan), G[, sum(near, na.rm = TRUE)], G[, sum(near_det4, na.rm = TRUE)], length(cand)))

# ---- 7. convergencia (N de evaluacion) y estabilidad de las clasificaciones (N de entrenamiento)
conv_plans <- unique(c(Sm[reference == TRUE, plan], fr$plan,
                       Sm[abs(det4 - CRITERIA$det4_min) < 0.05 | abs(p_neg - CRITERIA$p_neg_max) < 0.05, plan]))
if (length(conv_plans) > 300) conv_plans <- unique(c(Sm[reference == TRUE, plan], sample(conv_plans, 300)))
conv <- cached("convergence", convergence(scr$agg, conv_plans))
fwrite(conv$need[cp$plans[, .(plan, plan_id)], on = "plan", nomatch = NULL], file.path(P$tables, "pilot_convergence_N.csv"))
fwrite(conv$se, file.path(P$tables, "pilot_convergence_se.csv"))
stab <- cached("ranking_stability", ranking_stability(train_seeds, U, sizes = c(10L, 25L), reps = 3L, cores = CORES))
fwrite(stab, file.path(P$tables, "pilot_ranking_stability.csv"))

# ---- 8. resumenes del tiempo hasta la deteccion y de los episodios largos
cv <- scr$curve
TTD <- data.table(plan = rep(cv$plans, times = length(TTD_WEEKS)), week = rep(TTD_WEEKS, each = length(cv$plans)),
                  F = as.vector(cv$sum) / rep(cv$risk, each = length(cv$plans)))
TTD <- cp$plans[, .(plan, plan_id)][TTD, on = "plan"]
fwrite(TTD[plan %in% cand], file.path(P$tables, "pilot_ttd_curves.csv"))
LA <- scr$long_agg[, .(n_long = sum(n_long), det_long = sum(sum_det) / sum(n_long)), by = plan]
LA <- cp$plans[, .(plan, plan_id)][LA, on = "plan"]
fwrite(LA, file.path(P$tables, "pilot_long_episodes.csv"))

# ---- 9. figuras
for (m in c("det4", "p_neg", "sp_median")) save_fig(fig_frontier(Sm, m), paste0("pilot_frontier_", m))
save_fig(fig_sp_moment(Sm), "pilot_sp_by_moment", h = 140)
ref_lab <- Sm[reference == TRUE & day == "rot", setNames(family, plan_id)]
best_adm <- if (nrow(adm)) setNames(paste("Best admissible:", adm$plan_id[1]), adm$plan_id[1]) else NULL
save_fig(fig_ttd(TTD, c(ref_lab, best_adm)), "pilot_ttd")
save_fig(fig_convergence(conv$se), "pilot_convergence", h = 70)

# ---- 10. robustez de los planes de la frontera, los mejores admisibles y los de referencia (requiere todas las iteraciones perturbadas)
ROB_OK <- idx[set == "robust", .N] >= length(ROBUST_SCENARIOS) * length(eval_seeds)
if (!ROB_OK) cat(sprintf("robustness skipped: %d perturbed runs ingested\n", idx[set == "robust", .N]))
if (ROB_OK) {
cp_r <- cached("plans_robust", compile_plans(rk, U, grid = cp$plans[plan %in% cand, !c("plan", "plan_id", "feasible")]))
pe_r <- prepare_eval(cp_r, U)
map_r <- data.table(plan_r = cp_r$plans$plan, plan_id = cp_r$plans$plan_id)
rob <- cached("robust_eval", {
  t0 <- tic()
  rr <- rbindlist(lapply(c("base", ROBUST_SCENARIOS), function(sc) {
    seeds <- if (sc == "base") eval_seeds else idx[scenario == sc, seed]
    if (!length(seeds)) return(NULL)
    rbindlist(lapply(eval_set(sc, seeds, pe_r, CORES, curves = FALSE, long = FALSE), `[[`, "agg"), use.names = TRUE)
  }))
  list(agg = rr, wall = tic() - t0)
})
SR <- summarise_plans(rob$agg)
SR <- cp_r$plans[, .(plan, plan_id, family, reference)][SR, on = "plan"]
RT <- robustness_table(SR[window == "main"])
RT <- map_r[RT, on = c(plan_r = "plan")]
fwrite(SR, file.path(P$tables, "pilot_robustness_summary.csv"))
fwrite(RT, file.path(P$tables, "pilot_robustness_table.csv"))
}

# ---- 11. recursos
man <- rbindlist(lapply(list.files(P$raw, "_pilot.*\\.manifest$", full.names = TRUE), function(f) {
  l <- readLines(f); g <- function(k) sub(paste0("^", k, ": "), "", grep(paste0("^", k, ":"), l, value = TRUE))
  data.table(exp = g("experiment"), threads = as.integer(g("threads")), elapsed_s = as.numeric(g("elapsed_s")),
             runs = as.integer(g("runs_in_table")), rc = as.integer(g("exit_code")))
}))
res <- list(
  sim = man[, .(exp, threads, runs, elapsed_s, thread_s_per_run = elapsed_s * threads / runs, rc)],
  screen = data.table(plans = nrow(PL), seeds = length(eval_seeds), cores = CORES, wall_s = scr$wall,
                      s_per_seed_median = median(scr$elapsed_seed), peak_rss_mb_max = max(scr$rss)),
  robust = if (ROB_OK) data.table(plans = length(cand), runs = nrow(unique(rob$agg[, .(scenario, seed)])), wall_s = rob$wall),
  disk = data.table(states_gz_mb = sum(file.size(list.files(P$states, full.names = TRUE))) / 2^20,
                    parquet_mb = sum(file.size(list.files(file.path(P$proc, "states"), full.names = TRUE))) / 2^20,
                    runs = nrow(idx)))
saveRDS(res, file.path(OUT, "resources.rds"))
print(res)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_pilot.txt"))
cat("PILOT_ANALYSIS_DONE\n")
