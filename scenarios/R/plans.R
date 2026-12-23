# Espacio de planes y planes de referencia.
#
# Un plan es una lista de eventos de muestreo (semana, dia, momento) y, para cada evento, una *estructura*:
# el conjunto de unidades analiticas muestreadas (una unidad es una esponja o una muestra compuesta de hasta
# 5 esponjas de la misma zona, solo en las zonas 2-3). Muchos planes comparten estructura (todas las
# frecuencias y dias de una clasificacion/n/momento/bloque/composicion), asi que se evaluan una vez por instantanea.
#   kind "det":  unidades fijas.
#   kind "rand": unidades sorteadas en cada evento (RAND, ZPROP, SUL-RAND); se evaluan por Monte Carlo
#                (N_DRAWS sorteos por semilla e instantanea).

FREQS   <- c("monthly", "fortnightly", "weekly", "twice")
COMPS   <- c("none", "comp_nodil", "comp_dil")
DAYS1   <- c("Mon", "Tue", "Wed", "Thu", "Fri", "rot")
DAYS2   <- c("MonThu", "rot")
N_DRAWS <- 50L
COMP_MAX <- 5L

# Eventos de una opcion de frecuencia/dia en las semanas 1-104 (todas; las ventanas se aplican despues).
schedule <- function(freq, day) {
  weeks <- switch(freq, monthly = seq(1L, N_WEEKS, 4L), fortnightly = seq(1L, N_WEEKS, 2L),
                  weekly = 1:N_WEEKS, twice = 1:N_WEEKS, quarterly = seq(1L, N_WEEKS, 13L))
  if (freq == "twice") {
    pairs <- list(c(1L, 4L), c(2L, 5L), c(1L, 3L), c(2L, 4L), c(3L, 5L))   # rot: cada dia dos veces cada 5 semanas
    d <- if (day == "MonThu") rep(list(c(1L, 4L)), length(weeks)) else pairs[(weeks - 1L) %% 5L + 1L]
    ev <- data.table(week = rep(weeks, each = 2L), day = unlist(d))
  } else {
    ev <- data.table(week = weeks, day = if (day == "rot") (seq_along(weeks) - 1L) %% 5L + 1L else match(day, DAYS1))
  }
  ev[, e := .I][]
}

# Unidades a partir de un conjunto ordenado de puntos: los puntos de zona 1 siempre por separado; las zonas
# 2-3 en muestras compuestas de hasta 5 esponjas de la misma zona, en el orden dado.
make_units <- function(pts, zone, comp) {
  if (comp == "none") return(as.list(pts))
  z <- zone[pts]
  out <- as.list(pts[z == 1L])
  for (zz in 2:3) {
    q <- pts[z == zz]
    if (length(q)) out <- c(out, split(q, (seq_along(q) - 1L) %/% COMP_MAX))
  }
  unname(out)
}

zprop_alloc <- function(n, sizes) {
  a <- n * sizes / sum(sizes); f <- floor(a)
  r <- n - sum(f)
  if (r > 0) f[order(-(a - f))[seq_len(r)]] <- f[order(-(a - f))[seq_len(r)]] + 1
  setNames(as.integer(f), names(sizes))
}

# ---------------------------------------------------------------------------------- estructuras
new_registry <- function() {
  e <- new.env()
  e$tab <- list(); e$units <- list(); e$index <- character(0)
  e
}
add_struct <- function(reg, key, moment, kind, units = NULL, n = NA_integer_, comp = "none", family = NA_character_) {
  hit <- match(key, reg$index)
  if (!is.na(hit)) return(hit)
  id <- length(reg$index) + 1L
  reg$index[id] <- key
  reg$tab[[id]] <- data.table(struct = id, skey = key, moment = moment, kind = kind, n = n, comp = comp, family = family)
  reg$units[[id]] <- units
  id
}

# ---------------------------------------------------------------------------------- la malla de planes
plan_grid <- function() {
  g1 <- CJ(family = c("G-LIBRE", "G-Z1", "CLUST"), rotation = c("fixed", "rotating"), n = NS,
           moment = names(PLAN_MOMENTS), fd = c(paste0(c("monthly", "fortnightly", "weekly"), "|", rep(DAYS1, each = 3)),
                                                 paste0("twice|", DAYS2)), comp = COMPS, sorted = FALSE)
  g2 <- CJ(family = c("ZPROP", "RAND"), rotation = "none", n = NS, moment = names(PLAN_MOMENTS),
           fd = unique(g1$fd), comp = COMPS, sorted = FALSE)
  g <- rbind(g1, g2)
  g[, c("freq", "day") := tstrsplit(fd, "|", fixed = TRUE)][, fd := NULL]
  g[, reference := FALSE]
  g[]
}

reference_grid <- function() {
  # FDA-END (anadido el 3-nov-2026, decision D03): los mismos puntos que FDA, muestreados al final de la
  # produccion, el momento que prefiere la FDA (2017, seccion XIII.D.4).
  r <- rbind(CJ(family = c("FDA", "SUL-Z3", "SUL-RAND", "SUL-MODEL"), freq = "weekly", day = DAYS1, moment = "H4"),
             CJ(family = "FDA-END", freq = "weekly", day = DAYS1, moment = "END"),
             CJ(family = "MIN-ES", freq = "quarterly", day = DAYS1, moment = "POST"))
  r[, `:=`(rotation = "none", n = NA_integer_, comp = "none", reference = TRUE)][]
}

plan_label <- function(g) g[, fifelse(reference, sprintf("%s|%s|%s|%s", family, freq, day, moment),
                                      sprintf("%s|%s|n%d|%s|%s|%s|%s", family, rotation, n, freq, day, moment, comp))]

# Unidades de cada evento FDA (evento semanal e): zona 1, 8 puntos que rotan entre los 30 puntos de zona 1
# (todos en 4 semanas); zona 2, 5 puntos rotatorios; zona 3, 5 puntos cada dos semanas, rotatorios.
fda_points <- function(e, U) {
  z1 <- U[zone == 1L, idx]; z2 <- U[zone == 2L, idx]; z3 <- U[zone == 3L, idx]
  rot <- function(v, size, j) v[((j - 1L) * size + 0:(size - 1L)) %% length(v) + 1L]
  c(rot(z1, 8L, e), rot(z2, 5L, e), if (e %% 2L == 1L) rot(z3, 5L, (e + 1L) %/% 2L))
}
fda_count <- function(e) 13L + 5L * (e %% 2L == 1L)

# Compila la malla completa (+ referencias) en el registro de estructuras y la tabla de eventos de los planes.
# Devuelve list(plans, events, structs, units).
compile_plans <- function(rk, U, grid = rbind(plan_grid(), reference_grid(), fill = TRUE)) {
  reg <- new_registry()
  grid <- copy(grid)
  grid[, plan := .I][, plan_id := plan_label(grid)]
  ev_cache <- list()
  evs <- vector("list", nrow(grid)); keep <- rep(TRUE, nrow(grid))
  for (pi in seq_len(nrow(grid))) {
    g <- grid[pi]
    ck <- paste(g$freq, g$day)
    if (is.null(ev_cache[[ck]])) ev_cache[[ck]] <- schedule(g$freq, g$day)
    ev <- copy(ev_cache[[ck]])
    mo <- match(g$moment, MOMENTS)
    if (g$family %in% c("G-LIBRE", "G-Z1", "CLUST")) {
      blocks <- if (g$rotation == "fixed") 1L else 1:2
      sid <- integer(2)
      for (b in blocks) {
        pts <- ranking_points(rk, g$family, g$moment, g$n, b)
        if (is.null(pts)) { keep[pi] <- FALSE; break }
        sid[b] <- add_struct(reg, sprintf("%s|n%d|%s|b%d|%s", g$family, g$n, g$moment, b, g$comp), mo, "det",
                             make_units(pts, U$zone, g$comp), g$n, g$comp, g$family)
      }
      if (!keep[pi]) next
      ev[, struct := if (g$rotation == "fixed") sid[1] else sid[(e - 1L) %% 2L + 1L]]
    } else if (g$family %in% c("ZPROP", "RAND")) {
      ev[, struct := add_struct(reg, sprintf("%s|n%d|%s|%s", g$family, g$n, g$moment, g$comp), mo, "rand",
                                n = g$n, comp = g$comp, family = g$family)]
    } else if (g$family %in% c("FDA", "FDA-END")) {
      ev[, struct := vapply(e, function(j) add_struct(reg, sprintf("%s|e%d", g$family, j), mo, "det",
                                                       as.list(fda_points(j, U)), length(fda_points(j, U))), 0L)]
    } else if (g$family == "SUL-Z3") {
      z3 <- U[zone == 3L, idx]; cnt <- fda_count(ev$e); off <- cumsum(c(0L, cnt[-length(cnt)]))
      ev[, struct := vapply(seq_along(e), function(j) add_struct(reg, sprintf("SUL-Z3|e%d", e[j]), mo, "det",
                       as.list(z3[(off[j] + seq_len(cnt[j]) - 1L) %% length(z3) + 1L]), cnt[j]), 0L)]
    } else if (g$family == "SUL-RAND") {
      ev[, struct := vapply(fda_count(e), function(cn) add_struct(reg, sprintf("RAND|n%d|H4|none", cn), mo, "rand",
                                                                  n = cn, comp = "none", family = "RAND"), 0L)]
    } else if (g$family == "SUL-MODEL") {
      ev[, struct := vapply(fda_count(e), function(cn) add_struct(reg, sprintf("SUL-MODEL|n%d", cn), mo, "det",
                       as.list(rk$by_moment$H4$CLUST[seq_len(cn)]), cn, family = "CLUST"), 0L)]
    } else if (g$family == "MIN-ES") {
      ev[, struct := add_struct(reg, "MIN-ES", mo, "det", as.list(U[zone == 1L & !operator, idx]), 24L)]
    }
    ev[, `:=`(plan = pi, k = snap_k(week, day, mo))]
    evs[[pi]] <- ev
  }
  structs <- rbindlist(reg$tab)
  units <- reg$units
  # Las variantes compuestas cuyas unidades son todas esponjas sueltas duplican el plan "none": se eliminan.
  single <- vapply(seq_along(units), function(s) structs$kind[s] == "det" && all(lengths(units[[s]]) == 1L), logical(1))
  events <- rbindlist(evs)
  dup <- events[, .(all_single = all(single[struct])), by = plan][all_single == TRUE, plan]
  keep[grid$comp != "none" & grid$plan %in% dup] <- FALSE
  grid[, feasible := keep]
  events <- events[plan %in% grid[feasible == TRUE, plan]]
  list(plans = grid, events = events, structs = structs, units = units)
}

# Esfuerzo por plan (parte determinista; en las estructuras aleatorias el numero de unidades se promedia en
# la evaluacion): esponjas y unidades por evento.
struct_effort <- function(cp) {
  cp$structs[, `:=`(swabs = fifelse(kind == "det", vapply(cp$units, function(u) length(unlist(u)), 0L), n),
                    n_units = fifelse(kind == "det", lengths(cp$units), NA_integer_))][]
}
