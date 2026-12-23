# Duracion de los episodios de los puntos de zona 1 (conjunto de evaluacion, escenario base) para la Fig. 5A.
# Misma definicion que evaluate.R: z1_point_episodes(), sin censurar, con inicio en la ventana principal.
# Rscript R/episode_durations.R <nucleos>     (ejecutar desde scenarios/)
suppressMessages({source("R/load.R"); library(parallel)})
cores <- as.integer(commandArgs(TRUE)[1]); if (is.na(cores)) cores <- 12L
U <- load_U()
if (!"threshold" %in% names(U)) U[, threshold := detect_threshold(area)]
one <- function(seed) {
  cont <- contaminated(load_seed("base", seed), U$threshold)
  ep <- z1_point_episodes(cont, U)[!censored & start_week >= min(WINDOW_MAIN)]
  ep[, .(seed, i, start_week, open, dur_weeks = (end_tick - start_tick) / WEEK_TICKS)]
}
D <- rbindlist(mclapply(SEED_SETS$eval, one, mc.cores = cores))
fwrite(D, file.path(P$tables, "final_z1_episode_durations.csv"))
cat(sprintf("episodes: %d | median %.2f w | P90 %.2f w | <=1 w %.1f%% | <=4 w %.1f%%\n", nrow(D),
            median(D$dur_weeks), quantile(D$dur_weeks, 0.9), 100 * mean(D$dur_weeks <= 1), 100 * mean(D$dur_weeks <= 4)))
