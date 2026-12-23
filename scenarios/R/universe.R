# Universo U, indexado de las instantaneas e importacion de las exportaciones de NetLogo.
#
# Las instantaneas se indexan como k = ((semana - 1) * 5 + (dia - 1)) * 4 + momento, con momento
# 1..4 = PRE, H4, END, POST (h8, h12, h15, h22), dia 1..5 = lunes..viernes y semana 1..104.
# Todos los modulos trabajan con matrices por semilla conc[k, i] (2080 x 109), i = fila de U.

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

ROOT <- normalizePath(Sys.getenv("SAMPLING_ROOT", "."), mustWork = TRUE)
P <- list(
  U        = file.path(ROOT, "docs", "universe_U.csv"),
  raw      = file.path(ROOT, "data", "raw"),
  states   = file.path(ROOT, "data", "raw", "states"),
  episodes = file.path(ROOT, "data", "raw", "episodes"),
  proc     = file.path(ROOT, "data", "processed"),
  tables   = file.path(ROOT, "results", "tables"),
  figures  = file.path(ROOT, "results", "figures")
)

MOMENTS  <- c("PRE", "H4", "END", "POST")
MOMENT_H <- c(PRE = 8L, H4 = 12L, END = 15L, POST = 22L)
N_WEEKS  <- 104L
N_DAYS   <- 5L
N_SNAP   <- N_WEEKS * N_DAYS * 4L
TICK_END <- 17472L            # el modelo se detiene al empezar la semana 105
WEEK_TICKS <- 168L

# Conjuntos de semillas; la robustez reutiliza las semillas de evaluacion (pareadas con la base).
SEED_SETS <- list(train = 200001:200300, eval = 100001:101000, robust = 100001:100300)
ROBUST_SCENARIOS <- c("mu-max-rt_P10", "mu-max-rt_P90", "maintenance-load_P10", "maintenance-load_P90",
                      "random-load_P10", "random-load_P90", "p31_P10", "p31_P90")

snap_k    <- function(week, day, moment) ((week - 1L) * N_DAYS + (day - 1L)) * 4L + moment
snap_tick <- function(week, day, moment) 168L * (week - 1L) + 24L * (day - 1L) + MOMENT_H[moment]

# Calendario de instantaneas: una fila por k.
SNAPS <- local({
  s <- CJ(week = 1:N_WEEKS, day = 1:N_DAYS, moment = 1:4)
  s[, k := snap_k(week, day, moment)]
  s[, tick := unname(snap_tick(week, day, moment))]
  setkey(s, k)
  s[]
})

load_U <- function() {
  U <- fread(P$U)
  U[, idx := .I]
  U[, operator := category == "employee"]
  U[]
}

# ---------------------------------------------------------------------------------- importacion
# Un fichero parquet por iteracion: data/processed/states/<escenario>_seed<semilla>.parquet con las columnas
# k (int), i (int), conc (double), ordenado por k y despues por i. `contaminated` no se guarda: es
# conc > umbral(area) (se comprobo en el test EX-cont de la Etapa 1).
states_parquet <- function(scenario, seed) file.path(P$proc, "states", sprintf("%s_seed%d.parquet", scenario, seed))

ingest_one <- function(f, U) {
  d <- fread(cmd = sprintf("zcat %s | tail -n +2", shQuote(f)),
             select = c("rep_seed", "scenario", "week", "day", "moment", "point_id", "conc"))
  stopifnot(nrow(d) == N_SNAP * nrow(U), uniqueN(d$rep_seed) == 1L, uniqueN(d$scenario) == 1L)
  d[, k := snap_k(week, day, match(moment, MOMENTS))]
  d[, i := match(point_id, U$point_id)]
  stopifnot(!anyNA(d$k), !anyNA(d$i))
  setorder(d, k, i)
  out <- states_parquet(d$scenario[1], d$rep_seed[1])
  write_parquet(d[, .(k = as.integer(k), i = as.integer(i), conc)], out, compression = "zstd")
  data.table(file = basename(f), scenario = d$scenario[1], seed = d$rep_seed[1])
}

# Convierte cada csv.gz exportado que aun no tiene parquet. Devuelve el indice de iteraciones.
ingest_states <- function(cores = 12L) {
  U <- load_U()
  dir.create(file.path(P$proc, "states"), recursive = TRUE, showWarnings = FALSE)
  fs <- list.files(P$states, "\\.csv\\.gz$", full.names = TRUE)
  fs <- fs[difftime(Sys.time(), file.mtime(fs), units = "secs") > 120]   # salta los ficheros que gzip podria estar escribiendo aun
  key <- sub("\\.csv\\.gz$", "", basename(fs))
  todo <- fs[!file.exists(file.path(P$proc, "states", paste0(key, ".parquet")))]
  if (length(todo)) {
    res <- parallel::mclapply(todo, ingest_one, U = U, mc.cores = cores)
    bad <- vapply(res, inherits, logical(1), "try-error")
    if (any(bad)) stop("ingestion failed: ", paste(todo[bad], collapse = ", "))
  }
  run_index()
}

run_index <- function() {
  f <- list.files(file.path(P$proc, "states"), "\\.parquet$")
  m <- regmatches(f, regexec("^(.+)_seed([0-9]+)\\.parquet$", f))
  idx <- data.table(scenario = vapply(m, `[`, "", 2), seed = as.integer(vapply(m, `[`, "", 3)))
  idx[, set := fifelse(scenario != "base", "robust",
                fifelse(seed %in% SEED_SETS$train, "train",
                fifelse(seed %in% SEED_SETS$eval, "eval", NA_character_)))]
  setorder(idx, set, scenario, seed)
  idx[]
}

# Episodios: un parquet para todas las iteraciones, con el indice del punto anadido.
ingest_episodes <- function() {
  U <- load_U()
  fs <- list.files(P$episodes, "\\.csv\\.gz$", full.names = TRUE)
  ep <- rbindlist(lapply(fs, function(f) fread(cmd = sprintf("zcat %s | tail -n +2", shQuote(f)))))
  ep[, i := match(point_id, U$point_id)]
  stopifnot(!anyNA(ep$i))
  write_parquet(ep, file.path(P$proc, "episodes.parquet"), compression = "zstd")
  ep[]
}

# Estado por semilla: matriz conc (N_SNAP x n).
load_seed <- function(scenario, seed, n = 109L) {
  d <- read_parquet(states_parquet(scenario, seed), col_select = "conc")
  matrix(d$conc, nrow = N_SNAP, ncol = n, byrow = TRUE)
}
