# Rendimiento del muestreo (sampling performance, SP; Sullivan et al. 2021) y su distribucion exacta.
#
# SP_r = (x_r / s_r - y_r / n) * 100, x_r ~ Poisson-binomial(u_r), con u_r las probabilidades de deteccion
# de las s_r unidades analiticas de la ronda r (una muestra compuesta es una unidad).
#   E[SP_r]     = (sum(u_r) / s_r - y_r / n) * 100
#   P(x_r = 0)  = prod(1 - u_r)
#   P(SP_r < 0) = P(x_r < s_r * y_r / n)

# Funcion de masa Poisson-binomial por programacion dinamica, vectorizada por filas.
# u: matriz R x s (filas = rondas). Devuelve la funcion de masa R x (s + 1) de x = 0..s.
poibin_pmf <- function(u) {
  u <- as.matrix(u)
  R <- nrow(u); s <- ncol(u)
  f <- matrix(0, R, s + 1L); f[, 1L] <- 1
  for (j in seq_len(s)) {
    pj <- u[, j]
    # nuevo f[x] = f[x] * (1 - pj) + f[x - 1] * pj, para x = j..0
    f[, 2:(j + 1L)] <- f[, 2:(j + 1L)] * (1 - pj) + f[, 1:j] * pj
    f[, 1L] <- f[, 1L] * (1 - pj)
  }
  f
}

# P(x < c) para cada fila, c = s * y / n (un numero real). x < c  <=>  x <= ceiling(c) - 1.
prob_x_below <- function(pmf, c) {
  m <- ceiling(c - 1e-9) - 1L                     # mayor x admisible (admite c entero)
  cdf <- pmf
  for (j in seq_len(ncol(pmf))[-1L]) cdf[, j] <- cdf[, j - 1L] + pmf[, j]
  out <- numeric(length(c))
  ok <- m >= 0L
  m <- pmin(m, ncol(pmf) - 1L)
  out[ok] <- cdf[cbind(which(ok), m[ok] + 1L)]
  out
}

# P(SP_r < 0) exacta para muchas rondas de tamanos posiblemente distintos.
# u_list: lista de vectores de probabilidades por unidad; y, n: valores reales por ronda. Las rondas se agrupan por s.
p_sp_negative <- function(u_list, y, n) {
  s <- lengths(u_list)
  out <- numeric(length(u_list))
  for (ss in unique(s[s > 0L])) {
    w <- which(s == ss)
    um <- matrix(unlist(u_list[w], use.names = FALSE), ncol = ss, byrow = TRUE)
    out[w] <- prob_x_below(poibin_pmf(um), ss * y[w] / n)
  }
  out
}

# Implementacion de referencia para una ronda (la usan los tests).
sp_round <- function(u, y, n) {
  s <- length(u)
  list(sp_mean = (sum(u) / s - y / n) * 100,
       p_zero  = prod(1 - u),
       p_neg   = prob_x_below(poibin_pmf(matrix(u, 1L)), s * y / n))
}
