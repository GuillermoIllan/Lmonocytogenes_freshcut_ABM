#!/usr/bin/env Rscript
# Fig. 4: diagramas de tornado de los PRCC de la prevalencia predicha de las muestras virtuales (estratos
#   de la validacion), antes (15:00) y despues (22:00) de la limpieza en los dias de muestreo, para
#   (A, B) toda la planta, (C, D) la zona 1, (E, F) la zona 2 y (G, H) la zona 3.
# La zona 3 agrupa las muestras de equipos (val-prev 3 c) y de suelo (val-floor-prev 3 c), y toda la planta
# agrupa todos los puntos muestreados; cada iteracion se pondera por el numero real de muestras de cada
# componente, igual que en la Fig. 3 (scripts_R/analyze_final_validation.R, violin_stratum()).
# PRCC como en la Fig. 4 (epiR::epi.prcc, 51 parametros, 1000 iteraciones, Bonferroni 0.05/51).
# Uso: Rscript make_fig4_prcc.R [final_validation.csv] [table_prcc_valprev_summary.csv]
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(patchwork)})

args <- commandArgs(trailingOnly = TRUE)
BASE <- Sys.getenv("VALIDATION_DIR", "../../validation")
BS_CSV <- if (length(args) >= 1) args[1] else file.path(BASE, "results_raw", "final_validation.csv")
SUMM   <- if (length(args) >= 2) args[2] else file.path(BASE, "results_analysis", "results", "table_prcc_valprev_summary.csv")
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))),
                 error = function(e) ".")

raw <- readLines(BS_CSV); hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text = paste(raw[hi:length(raw)], collapse = "\n"), check.names = FALSE)

inputs <- c("mu-max-rt","all-cln-reduction","all-dcln-reduction","raw-conc","raw-tc",
            "raw-prevalence","floor-cln-reduction","p-condensation",
            "p-food-dropped","spread-tc","p-patch-spread","p-water-spread","p-zone4-intro",
            "zone4-load","p-random-noise","random-load","maintenance-load",
            "prob-cleanable-cln","prob-cleanable-dcln",
            "tc11","tc12","tc13","tc14","tc15","tc21","tc22","tc24","tc25","tc31","tc34",
            "tc41","tc42","tc43","tc51","tc52",
            "p11","p12","p13","p14","p21","p22","p23","p24","p31","p32","p33","p34",
            "p41","p42","p43","p44")
X <- as.data.frame(lapply(inputs, function(v) as.numeric(d[[v]]))); names(X) <- inputs
k <- length(inputs); bonf <- 0.05 / k; N <- nrow(X)

# ---- salidas: prevalencia de las muestras virtuales por estrato, ponderada por el numero real de muestras ----
# muestras reales (Seccion 2.1): zona 1 60/26, zona 2 36/13, zona 3 equipos 66/31, suelo 15/7 (v5.3) (antes/despues)
nreal <- list(`0` = c(z1 = 60, z2 = 36, z3 = 66, fl = 15), `1` = c(z1 = 26, z2 = 13, z3 = 31, fl = 7))
comp <- function(c) cbind(z1 = as.numeric(d[[sprintf("val-prev 1 %d", c)]]),
                          z2 = as.numeric(d[[sprintf("val-prev 2 %d", c)]]),
                          z3 = as.numeric(d[[sprintf("val-prev 3 %d", c)]]),
                          fl = as.numeric(d[[sprintf("val-floor-prev 3 %d", c)]]))
wavg <- function(M, w) as.numeric(M[, names(w), drop = FALSE] %*% w / sum(w))
Y <- list()
for (c in 0:1) {
  M <- comp(c); w <- nreal[[as.character(c)]]
  Y[[paste0("WF", c)]] <- wavg(M, w)
  Y[[paste0("Z1", c)]] <- M[, "z1"]
  Y[[paste0("Z2", c)]] <- M[, "z2"]
  Y[[paste0("Z3", c)]] <- wavg(M, w[c("z3", "fl")])
}
# orden de los paneles: filas = toda la planta, zona 1, zona 2, zona 3; columnas = antes, despues
panels <- data.frame(tag = LETTERS[1:8],
                     key = c("WF0","WF1","Z10","Z11","Z20","Z21","Z30","Z31"),
                     title = c("Whole facility, pre-cleaning", "Whole facility, post-cleaning",
                               "Zone 1, pre-cleaning", "Zone 1, post-cleaning",
                               "Zone 2, pre-cleaning", "Zone 2, post-cleaning",
                               "Zone 3, pre-cleaning", "Zone 3, post-cleaning"))

res <- bind_rows(lapply(seq_len(nrow(panels)), function(i) {
  z <- epiR::epi.prcc(data.frame(X, y = Y[[panels$key[i]]]), sided.test = 2)
  g <- if ("gamma" %in% names(z)) z$gamma else z$est
  data.frame(panel = panels$tag[i], key = panels$key[i], input = inputs, PRCC = as.numeric(g), p = as.numeric(z$p.value))
}))
# las zonas 1 y 2 son identicas al resumen suplementario publicado: se comprueba
s <- read.csv(SUMM, check.names = FALSE)
chk <- c(Z10 = "Z1 pre", Z11 = "Z1 post", Z20 = "Z2 pre", Z21 = "Z2 post")
for (kk in names(chk)) {
  ref <- setNames(s[[chk[kk]]], s$input); r <- res[res$key == kk, ]
  stopifnot(all(abs(round(r$PRCC, 3) - ref[r$input]) < 1e-9))
}
res$sig <- res$p < bonf
thr <- { tq <- qt(1 - bonf / 2, N - 2); tq / sqrt(tq^2 + N - 2) }
cat(sprintf("N = %d, k = %d, Bonferroni P = %.5f, |PRCC| threshold = %.3f\n", N, k, bonf, thr))
print(res %>% filter(sig) %>% count(panel, key))

# ---- simbolos (como en la Fig. 4) ----
mat <- c("1" = "S", "2" = "P", "3" = "C", "4" = "H", "5" = "G")
zon <- c("1" = "1", "2" = "2", "3" = "3", "4" = "E")
sym <- c(`mu-max-rt` = "mu",
         `raw-prevalence` = "italic(R)", `raw-conc` = "italic(C)", `raw-tc` = "italic(a)",
         `p-zone4-intro` = "italic(p)[z]", `zone4-load` = "italic(N)[z]",
         `p-random-noise` = "italic(p)[r]", `random-load` = "italic(N)[r]", `maintenance-load` = "italic(N)[m]",
         `all-cln-reduction` = "italic(h)", `all-dcln-reduction` = "italic(h)[d]", `floor-cln-reduction` = "italic(h)[f]",
         `prob-cleanable-cln` = "italic(g)", `prob-cleanable-dcln` = "italic(g)[d]",
         `p-patch-spread` = "italic(p)[t]", `p-water-spread` = "italic(p)[w]", `spread-tc` = "italic(b)",
         `p-food-dropped` = "italic(p)[f]", `p-condensation` = "italic(p)[c]")
for (v in grep("^p[0-9]{2}$", inputs, value = TRUE)) {
  ij <- strsplit(sub("^p", "", v), "")[[1]]
  sym[v] <- sprintf('italic(t)[%s]', paste0('"', zon[ij[1]], zon[ij[2]], '"'))
}
for (v in grep("^tc[0-9]{2}$", inputs, value = TRUE)) {
  ij <- strsplit(sub("^tc", "", v), "")[[1]]
  sym[v] <- sprintf('italic(tc)[%s %%->%% %s]', mat[ij[1]], mat[ij[2]])
}
res$sym <- sym[res$input]

XL <- 0.6
res$nlp <- -log10(pmax(res$p, .Machine$double.xmin))
NLP_LIM <- c(-log10(bonf), max(res$nlp[res$sig]))
cat(sprintf("-log10 P range of significant PRCC: %.1f to %.1f\n", NLP_LIM[1], NLP_LIM[2]))
theme_pub <- theme_classic(base_size = 9) +
  theme(axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        axis.text = element_text(colour = "grey15"), axis.text.y = element_text(size = 8.5),
        plot.title = element_text(size = 9, face = "bold", hjust = 0),
        plot.tag = element_text(face = "bold", size = 11),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

panel_plot <- function(pn) {
  r <- res %>% filter(panel == pn, sig) %>% arrange(abs(PRCC)) %>% mutate(input = factor(input, levels = input))
  ggplot(r, aes(PRCC, input, fill = nlp)) +
    geom_vline(xintercept = c(-thr, thr), linetype = "22", linewidth = 0.3, colour = "grey55") +
    geom_col(width = 0.72, colour = "grey20", linewidth = 0.2) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey20") +
    geom_text(aes(label = sub("-", "−", sprintf("%.2f", PRCC)), hjust = ifelse(PRCC > 0, -0.15, 1.15)),
              size = 2.3, colour = "grey20") +
    scale_y_discrete(labels = setNames(parse(text = r$sym), r$input)) +
    scale_x_continuous(limits = c(-XL, XL), breaks = seq(-0.6, 0.6, 0.2), expand = expansion(add = c(0.02, 0.1)),
                       labels = function(x) sub("-", "−", sprintf("%.1f", x))) +
    scale_fill_gradient(low = "white", high = "black", trans = "log10", limits = NLP_LIM,
                        breaks = c(NLP_LIM[1], 10, 30, NLP_LIM[2]), labels = function(b) sprintf("%.0f", b),
                        oob = scales::squish, name = expression(-log[10] * italic(P))) +
    labs(x = "PRCC", y = NULL, title = panels$title[panels$tag == pn], tag = pn) +
    coord_cartesian(clip = "off") +
    theme_pub
}
nsig <- res %>% filter(sig) %>% count(panel)
rowh <- sapply(list(c("A","B"), c("C","D"), c("E","F"), c("G","H")),
               function(t) max(nsig$n[nsig$panel %in% t]) + 2.5)   # altura de la fila ~ numero de barras
fig <- wrap_plots(lapply(panels$tag, panel_plot), ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rowh) &
  theme(legend.position = "bottom", legend.key.size = unit(3.5, "mm"), legend.text = element_text(size = 8),
        plot.margin = margin(3, 6, 3, 3))
fig <- fig & guides(fill = guide_colourbar(barwidth = unit(45, "mm"), barheight = unit(3, "mm"),
                                           frame.colour = "grey30", ticks.colour = "grey30", title.vjust = 0.85))

W <- 190; H <- 235
for (ext in c("png", "tiff")) {
  f <- file.path(here, paste0("Fig4_prcc.", ext))
  if (ext == "tiff") ggsave(f, fig, width = W, height = H, units = "mm", dpi = 600, compression = "lzw")
  else ggsave(f, fig, width = W, height = H, units = "mm", dpi = 600)
}
ggsave(file.path(here, "Fig4_prcc.pdf"), fig, width = W, height = H, units = "mm", device = cairo_pdf)
write.csv(res %>% select(-sym) %>% mutate(PRCC = round(PRCC, 4), p = signif(p, 4)) %>% arrange(panel, desc(abs(PRCC))),
          file.path(here, "Fig4_prcc_values.csv"), row.names = FALSE)
cat("OK", here, "\n")
