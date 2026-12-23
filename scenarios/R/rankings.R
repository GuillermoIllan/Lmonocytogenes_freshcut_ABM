# Clasificaciones de puntos construidas solo con las semillas de entrenamiento.
#
# Rondas de entrenamiento del momento m: instantaneas (semilla, semana de la ventana, dia 1-5, momento m) con
# al menos un punto de zona 1 contaminado. Las clasificaciones se construyen por separado para PRE, H4 y END,
# los momentos que puede usar un plan.
#   G-LIBRE  maximizacion voraz de la cobertura C(S) = media_r [1 - prod_{i en S} (1 - p_ri)]
#            (submodular monotona -> garantia (1 - 1/e)); una ordenacion de 80 puntos (2 x 40).
#   G-Z1     igual, con la restriccion de >= ceiling(n / 2) puntos de zona 1 en cada bloque de n puntos;
#            se construye para cada n (bloque 1 = plan fijo, bloques 1-2 = plan rotatorio).
#   CLUST    agrupamiento jerarquico (Ward sobre ACP, FactoMineR::HCPC) de los perfiles de contaminacion de
#            los puntos; conglomerados ordenados por riesgo (p medio en las rondas de entrenamiento); puntos
#            ordenados por una secuencia D'Hondt sobre los conglomerados de alto riesgo (proporcional al
#            tamano) y despues el resto.


PLAN_MOMENTS <- c(PRE = 1L, H4 = 2L, END = 3L)
WINDOW_MAIN  <- 53:104

# Matrices de entrenamiento de una semilla: lista por momento de filas de p (instantaneas con zona 1
# contaminada) y los acumuladores del perfil de cada punto que usa CLUST.
training_seed <- function(seed, U, weeks = WINDOW_MAIN, scenario = "base") {
  conc <- load_seed(scenario, seed, nrow(U))
  p <- p_matrix(conc, U$threshold)
  cont <- p > 0
  z1 <- U$zone == 1L
  win <- SNAPS$week %in% weeks
  z1any <- rowSums(cont[, z1, drop = FALSE]) > 0
  byM <- lapply(1:3, function(m) p[win & SNAPS$moment == m & z1any, , drop = FALSE])
  names(byM) <- names(PLAN_MOMENTS)
  # Perfil: por momento, numero de instantaneas contaminadas y suma de p (todas las de la ventana);
  # contaminacion condicionada a que la zona 1 este contaminada; persistencia diaria en END (hoy y manana).
  prof <- list(n_snap = vapply(1:4, function(m) sum(win & SNAPS$moment == m), 0),
               cont = sapply(1:4, function(m) colSums(cont[win & SNAPS$moment == m, , drop = FALSE])),
               psum = sapply(1:4, function(m) colSums(p[win & SNAPS$moment == m, , drop = FALSE])),
               n_z1 = sum(win & z1any), cont_z1 = colSums(cont[win & z1any, , drop = FALSE]))
  endk <- which(win & SNAPS$moment == 3L)
  prof$persist_num <- colSums(cont[endk[-length(endk)], , drop = FALSE] & cont[endk[-1L], , drop = FALSE])
  prof$persist_den <- colSums(cont[endk[-length(endk)], , drop = FALSE])
  list(rounds = byM, prof = prof)
}

training_data <- function(seeds, U, cores = 12L, ...) {
  tr <- parallel::mclapply(seeds, training_seed, U = U, mc.cores = cores, ...)
  if (any(vapply(tr, inherits, logical(1), "try-error"))) stop("training data failed")
  rounds <- lapply(names(PLAN_MOMENTS), function(m) do.call(rbind, lapply(tr, function(x) x$rounds[[m]])))
  names(rounds) <- names(PLAN_MOMENTS)
  sumf <- function(f) Reduce(`+`, lapply(tr, function(x) x$prof[[f]]))
  prof <- sapply(names(tr[[1]]$prof), sumf, simplify = FALSE)
  list(rounds = rounds, prof = prof, seeds = seeds)
}

# ---------------------------------------------------------------------------------- voraz
# P: probabilidades de deteccion rondas x puntos. Anade los puntos de uno en uno maximizando la ganancia de
# cobertura; `allowed(step, chosen)` devuelve el conjunto de candidatos admisibles (logico sobre los puntos).
greedy_order <- function(P, k, allowed = NULL, start = integer(0)) {
  q <- if (length(start)) apply(1 - P[, start, drop = FALSE], 1, prod) else rep(1, nrow(P))
  chosen <- start
  for (step in seq_len(k)) {
    cand <- rep(TRUE, ncol(P)); cand[chosen] <- FALSE
    if (!is.null(allowed)) cand <- cand & allowed(step, chosen)
    if (!any(cand)) return(c(chosen, rep(NA_integer_, k - step + 1L)))
    gain <- drop(crossprod(q, P)) / nrow(P)      # ganancia esperada de cobertura de cada punto
    gain[!cand] <- -Inf
    j <- which.max(gain)                         # empates -> el indice menor (determinista)
    chosen <- c(chosen, j)
    q <- q * (1 - P[, j])
  }
  chosen
}
coverage <- function(P, S) mean(1 - apply(1 - P[, S, drop = FALSE], 1, prod))

# G-Z1 para n puntos por ronda: bloque 1 (puestos 1..n) y bloque 2 (puestos n+1..2n), cada uno con
# >= ceiling(n/2) puntos de zona 1. El bloque 2 es NA cuando la zona 1 no tiene puntos suficientes.
greedy_z1 <- function(P, n, z1) {
  need <- ceiling(n / 2)
  block <- function(start) {
    greedy_order(P, n, start = start, allowed = function(step, chosen) {
      inblock <- chosen[seq_along(chosen) > length(start)]
      have <- sum(z1[inblock]); left <- n - step + 1L
      if (need - have >= left) z1 else rep(TRUE, length(z1))
    })
  }
  b1 <- block(integer(0))
  if (sum(z1) - sum(z1[b1]) < need) return(c(b1, rep(NA_integer_, n)))
  b2 <- block(b1)
  if (anyNA(b2) || sum(z1[b2[(n + 1):(2 * n)]]) < need) return(c(b1, rep(NA_integer_, n)))
  b2
}

# ---------------------------------------------------------------------------------- CLUST
cluster_points <- function(prof, U) {
  prev <- sweep(prof$cont, 2, prof$n_snap, `/`)            # prevalencia de contaminacion por momento
  colnames(prev) <- paste0("prev_", MOMENTS)
  mp <- sweep(prof$psum[, 1:3], 2, prof$n_snap[1:3], `/`)   # probabilidad media de deteccion
  colnames(mp) <- paste0("p_", MOMENTS[1:3])
  X <- data.frame(prev, mp,
                  cond_z1 = prof$cont_z1 / max(prof$n_z1, 1),
                  persist = ifelse(prof$persist_den > 0, prof$persist_num / prof$persist_den, 0))
  rownames(X) <- U$point_id
  keep <- vapply(X, function(v) sd(v) > 0, logical(1))
  pca <- FactoMineR::PCA(X[, keep], scale.unit = TRUE, ncp = Inf, graph = FALSE)
  hc <- FactoMineR::HCPC(pca, nb.clust = -1, graph = FALSE, consol = FALSE)
  cl <- as.integer(as.character(hc$data.clust[U$point_id, "clust"]))
  list(features = X, cluster = cl, k = max(cl))
}

dhondt_order <- function(items, cl, weight) {
  # items: indices de los puntos por riesgo individual; cl: sus conglomerados; weight: tamanos de los conglomerados con nombre
  left <- split(items, cl)[as.character(unique(cl))]
  seats <- setNames(integer(length(left)), names(left))
  out <- integer(0)
  while (length(out) < length(items)) {
    avail <- names(left)[lengths(left) > 0]
    q <- weight[avail] / (seats[avail] + 1)
    c0 <- avail[which.max(q)]
    out <- c(out, left[[c0]][1]); left[[c0]] <- left[[c0]][-1]; seats[c0] <- seats[c0] + 1L
  }
  out
}

clust_order <- function(cluster, risk_point) {
  risk_cl <- tapply(risk_point, cluster, mean)
  high <- names(risk_cl)[risk_cl >= median(risk_cl)]
  size <- table(cluster); w <- setNames(as.numeric(size), names(size))
  ord_pts <- order(-risk_point, seq_along(risk_point))
  hi <- ord_pts[as.character(cluster[ord_pts]) %in% high]
  lo <- ord_pts[!as.character(cluster[ord_pts]) %in% high]
  c(dhondt_order(hi, cluster[hi], w), if (length(lo)) dhondt_order(lo, cluster[lo], w))
}

# ---------------------------------------------------------------------------------- todas las clasificaciones
NS <- c(5L, 10L, 15L, 20L, 30L, 40L)

build_rankings <- function(td, U) {
  z1 <- U$zone == 1L
  cl <- cluster_points(td$prof, U)
  out <- list(seeds = td$seeds, n_rounds = vapply(td$rounds, nrow, 0L), clusters = cl, by_moment = list())
  for (m in names(PLAN_MOMENTS)) {
    Pm <- td$rounds[[m]]
    risk <- colMeans(Pm)                                    # p medio en las rondas con zona 1 contaminada
    out$by_moment[[m]] <- list(
      `G-LIBRE` = greedy_order(Pm, 2L * max(NS)),
      `G-Z1`    = setNames(lapply(NS, function(n) greedy_z1(Pm, n, z1)), NS),
      CLUST     = clust_order(cl$cluster, risk),
      risk      = risk)
  }
  out
}

# Puntos del bloque b (1 o 2) de n puntos. NULL si no es posible.
ranking_points <- function(rk, ranking, moment, n, block = 1L) {
  bm <- rk$by_moment[[moment]]
  o <- if (ranking == "G-Z1") bm[["G-Z1"]][[as.character(n)]] else bm[[ranking]]
  pts <- o[((block - 1L) * n + 1L):(block * n)]
  if (length(pts) < n || anyNA(pts)) NULL else pts
}

rankings_table <- function(rk, U) {
  rbindlist(lapply(names(rk$by_moment), function(m) {
    bm <- rk$by_moment[[m]]
    rbind(data.table(moment = m, ranking = "G-LIBRE", n = NA_integer_, rank = seq_along(bm[["G-LIBRE"]]), idx = bm[["G-LIBRE"]]),
          rbindlist(lapply(names(bm[["G-Z1"]]), function(n) data.table(moment = m, ranking = "G-Z1", n = as.integer(n),
                                                                        rank = seq_along(bm[["G-Z1"]][[n]]), idx = bm[["G-Z1"]][[n]]))),
          data.table(moment = m, ranking = "CLUST", n = NA_integer_, rank = seq_along(bm$CLUST), idx = bm$CLUST))
  }))[, `:=`(point_id = U$point_id[idx], zone = U$zone[idx], category = U$category[idx])][]
}
