# Etapa 3: clasificaciones y conglomerados con las 300 semillas de entrenamiento, cribado de toda la malla de
# planes con las 200 primeras semillas de evaluacion, frontera preliminar y planes candidatos para la Etapa 4.
# Rscript R/run_stage3.R [nucleos]    (resultados intermedios en data/processed/stage3/)
# Requiere las 300 iteraciones de entrenamiento y las semillas de evaluacion 100001-100200; el resto puede
# estar aun ejecutandose.

source("R/load.R")
args <- commandArgs(TRUE)
CORES <- if (length(args)) as.integer(args[1]) else 20L
OUT <- file.path(P$proc, "stage3"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(P$tables, recursive = TRUE, showWarnings = FALSE)
U <- load_U()
N_SCREEN <- 200L
cached <- function(name, expr) {
  f <- file.path(OUT, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- proc.time()[["elapsed"]]; v <- force(expr)
  attr(v, "elapsed_s") <- proc.time()[["elapsed"]] - t0
  saveRDS(v, f); v
}
peak_rss_mb <- function() as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024

# ---- 1. importacion
ingest_states(min(CORES, 12L)); invisible(ingest_episodes())
idx <- run_index()
EP <- as.data.table(read_parquet(file.path(P$proc, "episodes.parquet")))
train_seeds <- SEED_SETS$train
eval_seeds <- SEED_SETS$eval[seq_len(N_SCREEN)]
miss <- c(setdiff(train_seeds, idx[set == "train", seed]), setdiff(eval_seeds, idx[set == "eval", seed]))
if (length(miss)) stop(length(miss), " training/screening runs not ingested yet, e.g. seed ", miss[1])
cat(sprintf("runs ingested: train %d, eval %d, robust %d\n", idx[set == "train", .N], idx[set == "eval", .N], idx[set == "robust", .N]))

# ---- 2. clasificaciones y conglomerados (solo semillas de entrenamiento)
td <- cached("training_data", training_data(train_seeds, U, cores = CORES))
rk <- cached("rankings", build_rankings(td, U))
fwrite(rankings_table(rk, U), file.path(P$tables, "stage3_rankings.csv"))
fwrite(data.table(point_id = U$point_id, zone = U$zone, category = U$category, cluster = rk$clusters$cluster,
                  rk$clusters$features), file.path(P$tables, "stage3_clusters.csv"))

# Estabilidad de las clasificaciones: mitades (semillas 1-150 frente a 151-300) y subconjuntos aleatorios frente a las 300.
stab <- cached("ranking_stability", {
  half <- lapply(split(train_seeds, rep(1:2, each = length(train_seeds) / 2)),
                 function(s) build_rankings(training_data(s, U, cores = CORES), U))
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  sh <- CJ(moment = names(PLAN_MOMENTS), ranking = c("G-LIBRE", "G-Z1", "CLUST"), n = NS, sorted = FALSE)
  sh[, jaccard := mapply(function(m, f, n) {
    a <- ranking_points(half[[1]], f, m, n); b <- ranking_points(half[[2]], f, m, n)
    if (is.null(a) || is.null(b)) NA_real_ else jac(a, b)
  }, moment, ranking, n)]
  list(split_half = sh, subsets = ranking_stability(train_seeds, U, sizes = c(50L, 150L), reps = 3L, cores = CORES))
})
fwrite(stab$split_half, file.path(P$tables, "stage3_ranking_split_half.csv"))
fwrite(stab$subsets, file.path(P$tables, "stage3_ranking_stability.csv"))

# ---- 3. planes
cp <- cached("plans", compile_plans(rk, U))
pe <- prepare_eval(cp, U)
fwrite(cp$plans, file.path(P$tables, "stage3_plan_grid.csv"))
cat(sprintf("plans: %d feasible of %d; structures %d; (structure, snapshot) pairs %d\n",
            cp$plans[, sum(feasible)], nrow(cp$plans), nrow(cp$structs), nrow(pe$pairs)))

# ---- 4. cribado: todos los planes en las 200 primeras semillas de evaluacion
pool <- function(r, what) {
  ok <- Filter(Negate(is.null), lapply(r, `[[`, what))
  if (!length(ok)) return(NULL)
  list(sum = Reduce(`+`, lapply(ok, function(x) if (what == "curve") x$sum else x$curve)),
       risk = Reduce(`+`, lapply(ok, `[[`, "risk")), plans = ok[[1]]$plans)
}
scr <- cached("screen_eval", {
  t0 <- proc.time()[["elapsed"]]
  r <- parallel::mclapply(eval_seeds, function(s) {
    v <- evaluate_seed("base", s, pe, U, episodes_all = EP); v$rss <- peak_rss_mb(); v
  }, mc.cores = CORES, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, logical(1), "try-error")
  if (any(bad)) stop("evaluation failed: ", r[[which(bad)[1]]])
  list(agg = rbindlist(lapply(r, `[[`, "agg"), use.names = TRUE), curve = pool(r, "curve"),
       long_agg = rbindlist(lapply(seq_along(r), function(j) if (!is.null(r[[j]]$long)) cbind(seed = eval_seeds[j], r[[j]]$long$agg)), use.names = TRUE),
       elapsed_seed = vapply(r, `[[`, 0, "elapsed"), rss = vapply(r, `[[`, 0, "rss"),
       n_ep = vapply(r, `[[`, 0L, "n_ep"), wall = proc.time()[["elapsed"]] - t0, cores = CORES)
})
S <- admissible(cp$plans[feasible == TRUE][summarise_plans(scr$agg), on = "plan"])
fwrite(S, file.path(P$tables, "stage3_screen_summary.csv"))
Sm <- S[window == "main"]

# ---- 5. frontera preliminar y candidatos
# Candidatos = planes a menos del 10 % de la frontera en alguna metrica (mejor valor alcanzable sin mas
# analisis al mes), mas todos los planes admisibles y las referencias.
best_at <- function(d, metric, higher) {
  o <- order(d$analyses_month); v <- d[[metric]][o]
  b <- if (higher) cummax(ifelse(is.na(v), -Inf, v)) else cummin(ifelse(is.na(v), Inf, v))
  b[match(seq_len(nrow(d)), o)]
}
G <- Sm[reference == FALSE]
G[, `:=`(b_det4 = best_at(G, "det4", TRUE), b_neg = best_at(G, "p_neg", FALSE), b_sp = best_at(G, "sp_median", TRUE),
         b_ind = best_at(G, "ind", TRUE))]
G[, `:=`(near_det4 = det4 >= 0.9 * b_det4, near_p_neg = p_neg <= b_neg + 0.10 * (1 - b_neg),
         near_sp = sp_median >= b_sp - 0.10 * abs(b_sp), near_ind = ind >= 0.9 * b_ind)]
G[, near := near_det4 | near_p_neg | near_sp | near_ind]
fr <- rbindlist(lapply(c("det4", "p_neg", "sp_median", "ind"), function(m)
  cbind(metric = m, frontier(G, m, higher = m != "p_neg")[, .(plan, plan_id, analyses_month, value = get(m))])))
fwrite(fr, file.path(P$tables, "stage3_frontier.csv"))
adm <- Sm[adm == TRUE][order(analyses_month, swabs_month, -sp_median)]
fwrite(adm, file.path(P$tables, "stage3_admissible.csv"))
cand_ids <- unique(c(G[near == TRUE, plan], adm$plan, fr$plan))   # fuera de Sm[]: `adm` tambien es una columna
cand <- Sm[plan %in% cand_ids | reference == TRUE]
cand <- G[, .(plan, near_det4, near_p_neg, near_sp, near_ind)][cand, on = "plan"]
fwrite(cand, file.path(P$tables, "stage3_candidates.csv"))
cat(sprintf("admissible %d; frontier %d; near-frontier %d (det4 %d, p_neg %d, sp %d, ind %d); candidates %d\n",
            nrow(adm), uniqueN(fr$plan), G[, sum(near, na.rm = TRUE)], G[, sum(near_det4, na.rm = TRUE)],
            G[, sum(near_p_neg, na.rm = TRUE)], G[, sum(near_sp, na.rm = TRUE)], G[, sum(near_ind, na.rm = TRUE)], nrow(cand)))

# Concordancia con el piloto (misma malla; clasificaciones del piloto con 50 semillas de entrenamiento y 50 de evaluacion).
pf <- file.path(P$tables, "pilot_screen_summary.csv")
if (file.exists(pf)) {
  pil <- fread(pf)[window == "main", .(plan_id, adm_pilot = adm, det4_pilot = det4)]
  cmp <- pil[Sm[, .(plan_id, adm, det4)], on = "plan_id"]
  fwrite(cmp[, .N, by = .(adm_pilot, adm)], file.path(P$tables, "stage3_vs_pilot_admissible.csv"))
}

# ---- 6. curvas de tiempo hasta la deteccion y figuras
cv <- scr$curve
TTD <- data.table(plan = rep(cv$plans, times = length(TTD_WEEKS)), week = rep(TTD_WEEKS, each = length(cv$plans)),
                  F = as.vector(cv$sum) / rep(cv$risk, each = length(cv$plans)))
TTD <- cp$plans[, .(plan, plan_id)][TTD, on = "plan"]
fwrite(TTD[plan %in% cand$plan], file.path(P$tables, "stage3_ttd_curves.csv"))
for (m in c("det4", "p_neg", "sp_median")) save_fig(fig_frontier(Sm, m), paste0("stage3_frontier_", m))
save_fig(fig_sp_moment(Sm), "stage3_sp_by_moment", h = 140)
ref_lab <- Sm[reference == TRUE & day == "rot", setNames(family, plan_id)]
best_adm <- if (nrow(adm)) setNames(paste("Cheapest admissible:", adm$plan_id[1]), adm$plan_id[1]) else NULL
save_fig(fig_ttd(TTD, c(ref_lab, best_adm)), "stage3_ttd")

# ---- 7. recursos
res <- list(train_data_s = attr(td, "elapsed_s"), screen = data.table(plans = nrow(cp$plans[feasible == TRUE]),
            seeds = length(eval_seeds), cores = CORES, wall_s = scr$wall, s_per_seed_median = median(scr$elapsed_seed),
            peak_rss_mb_max = max(scr$rss)))
saveRDS(res, file.path(OUT, "resources.rds"))
print(res)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_stage3.txt"))
cat("STAGE3_SCREEN_DONE\n")
