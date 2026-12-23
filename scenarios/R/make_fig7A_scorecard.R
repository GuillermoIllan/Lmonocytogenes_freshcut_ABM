# Fig. 7A por separado: tabla de puntuacion de los planes optimo, robusto y de referencia frente a los tres
# criterios de admisibilidad (deteccion en 4 semanas >= 0.90, mediana del SP >= 0, P(SP < 0) <= 0.20), con
# el esfuerzo mensual de laboratorio al lado. Los planes de referencia se muestran con dias rotatorios; la
# barra gris de la columna de deteccion abarca sus valores en cada dia fijo de la semana (lunes-viernes).
# Rscript R/make_fig7A_scorecard.R      (ejecutar desde scenarios/)

suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
TAB <- "results/tables"; OUT <- "results/figures/manuscript"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
relabel <- function(x) sub("^MIN-ES", "MIN-GHP", sub("^G-LIBRE", "G-FREE", x))

S   <- fread(file.path(TAB, "final_summary.csv"))[window == "main"][, family := relabel(family)]
SEL <- fread(file.path(TAB, "final_selected.csv"))
OPT <- SEL[selection == "base", plan_id]; ROB <- SEL[selection == "robust", plan_id]
THR_DET <- 0.90; THR_SP <- 0; THR_PNEG <- 0.20

ref_rot <- S[reference == TRUE & day == "rot"]
key <- data.table(plan_id = c(OPT, ROB, ref_rot$plan_id), lab = c("Optimal", "Robust", ref_rot$family))
P <- key[S, on = "plan_id", nomatch = 0]
P[, proposed := lab %in% c("Optimal", "Robust")]
# Filas: arriba los planes propuestos; despues los de referencia por deteccion decreciente.
ord <- c("Optimal", "Robust", P[proposed == FALSE][order(-det4), lab])
P[, lab := factor(lab, rev(ord))]

crit_lv <- c("Detection within 4 weeks\n(≥ 90%)", "Median SP\n(≥ 0)", "P(SP < 0)\n(≤ 0.20)")
L <- rbind(
  P[, .(lab, crit = crit_lv[1], v = det4,      ok = det4 >= THR_DET,  thr = THR_DET,  txt = sprintf("%.0f%%", 100 * det4))],
  P[, .(lab, crit = crit_lv[2], v = sp_median, ok = sp_median >= THR_SP, thr = THR_SP, txt = sprintf("%.1f", sp_median))],
  P[, .(lab, crit = crit_lv[3], v = p_neg,     ok = p_neg <= THR_PNEG, thr = THR_PNEG, txt = sprintf("%.2f", p_neg))])
L[, crit := factor(crit, crit_lv)][, ok := factor(ifelse(ok, "Meets criterion", "Fails criterion"), c("Meets criterion", "Fails criterion"))]

# Rango entre dias fijos (lunes-viernes) de los planes de referencia, solo en la columna de deteccion.
D <- S[reference == TRUE & day != "rot", .(lo = min(det4), hi = max(det4)), by = .(lab = family)]
D <- D[lab %in% levels(P$lab)][, lab := factor(lab, levels(P$lab))][, crit := factor(crit_lv[1], crit_lv)]

# Rangos de x por faceta (capa en blanco) para que las etiquetas nunca se corten.
B <- data.table(crit = factor(crit_lv, crit_lv), lo = c(-0.07, -16, -0.07), hi = c(1.05, 45, 1.05))
n_ref <- sum(!P$proposed)

ok_cols   <- c("Meets criterion" = "#0072B2", "Fails criterion" = "#D55E00")   # Okabe-Ito, apta para daltonicos
ok_shapes <- c("Meets criterion" = 16, "Fails criterion" = 4)

theme_pub <- theme_classic(base_size = 9) +
  theme(axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
        legend.key.size = unit(3.5, "mm"), legend.text = element_text(size = 7.5),
        strip.background = element_blank(), strip.text = element_text(size = 7.5, face = "bold", lineheight = 0.9),
        plot.tag = element_text(face = "bold"), panel.spacing.x = unit(4, "mm"))

pc <- ggplot(L, aes(v, lab)) +
  geom_blank(data = B, aes(x = lo, y = NULL), inherit.aes = FALSE) +
  geom_blank(data = B, aes(x = hi, y = NULL), inherit.aes = FALSE) +
  geom_vline(aes(xintercept = thr), linetype = "22", linewidth = 0.35, colour = "grey20") +
  geom_segment(data = D, aes(x = lo, xend = hi, y = lab, yend = lab), inherit.aes = FALSE,
               colour = "grey78", linewidth = 2.2, lineend = "round") +
  geom_point(aes(colour = ok, shape = ok), size = 2, stroke = 0.9) +
  geom_text(aes(label = txt), nudge_y = 0.36, size = 2.3, colour = "grey15") +
  facet_grid(. ~ crit, scales = "free_x") +
  scale_colour_manual(NULL, values = ok_cols) + scale_shape_manual(NULL, values = ok_shapes) +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_pub + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

pe <- ggplot(P, aes(analyses_month, lab)) +
  geom_col(aes(fill = proposed), width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", analyses_month)), hjust = -0.15, size = 2.3, colour = "grey15") +
  scale_fill_manual(values = c(`TRUE` = "grey25", `FALSE` = "grey70")) +
  scale_x_continuous(limits = c(0, 85), breaks = c(0, 30, 60), expand = c(0, 0)) +
  facet_grid(. ~ "Analyses\nper month") +
  labs(x = NULL, y = NULL) +
  theme_pub + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

fig <- pc + pe + plot_layout(widths = c(3, 0.75), guides = "collect") & theme(legend.position = "bottom")
base <- file.path(OUT, "Fig7A_scorecard")
ggsave(paste0(base, ".png"),  fig, width = 174, height = 82, units = "mm", dpi = 600)
ggsave(paste0(base, ".tiff"), fig, width = 174, height = 82, units = "mm", dpi = 600, compression = "lzw")
ggsave(paste0(base, ".pdf"),  fig, width = 174, height = 82, units = "mm", device = cairo_pdf)
cat("Saved", base, "{png,tiff,pdf}\n")
