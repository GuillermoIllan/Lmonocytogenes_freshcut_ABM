# Figs. 6 y 7 del articulo (analisis de escenarios, Resultados 3.5) a partir de las tablas de las Etapas 3/4.
# Rscript R/episode_durations.R 16      (una vez: escribe results/tables/final_z1_episode_durations.csv)
# Rscript R/make_fig6_fig7.R         (ejecutar desde scenarios/)
# Fig. 6: que determino la deteccion de los episodios de zona 1. Fig. 7: planes optimo, robusto y de referencia.
# Las familias de planes se renombran con las etiquetas del articulo: G-LIBRE -> G-FREE, MIN-ES -> MIN-GHP.

suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(ggrepel)})
TAB <- "results/tables"; OUT <- "results/figures/manuscript"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
relabel <- function(x) sub("^MIN-ES", "MIN-GHP", sub("^G-LIBRE", "G-FREE", x))

S   <- fread(file.path(TAB, "final_summary.csv"))[window == "main"][, family := relabel(family)]
SCR <- fread(file.path(TAB, "stage3_screen_summary.csv"))[window == "main" & reference == FALSE & feasible == TRUE]
FR  <- fread(file.path(TAB, "final_frontier.csv"))[metric == "det4"]
RS  <- fread(file.path(TAB, "final_robustness_summary.csv"))
LE  <- fread(file.path(TAB, "final_long_episodes.csv"))
SEL <- fread(file.path(TAB, "final_selected.csv"))
DUR <- fread(file.path(TAB, "final_z1_episode_durations.csv"))
OPT <- SEL[selection == "base", plan_id]; ROB <- SEL[selection == "robust", plan_id]

theme_pub <- theme_classic(base_size = 9) +
  theme(axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        legend.key.size = unit(3.5, "mm"), legend.text = element_text(size = 7.5),
        legend.title = element_text(size = 8), plot.tag = element_text(face = "bold"),
        strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"))
fam_cols  <- c("CLUST" = "#1b9e77", "G-FREE" = "#2c7fb8", "G-Z1" = "#7fcdbb", "ZPROP" = "#e6ab02", "RAND" = "grey60")
freq_cols <- c("Monthly" = "#fdcc8a", "Fortnightly" = "#fc8d59", "Weekly" = "#2c7fb8", "Twice weekly" = "#08306b")
plan_cols <- c("Optimal" = "black", "Robust" = "grey45", "FDA" = "#d7301f", "FDA-END" = "#fc8d59",
               "SUL-MODEL" = "#6a51a3", "SUL-RAND" = "#969696", "SUL-Z3" = "#8c510a", "MIN-GHP" = "#67001f")
THR <- 0.9

# Planes mostrados: optimo, robusto y la variante con dias rotatorios de cada plan de referencia.
ref_rot <- S[reference == TRUE & day == "rot"]
key <- data.table(plan_id = c(OPT, ROB, ref_rot$plan_id), label = c("Optimal", "Robust", ref_rot$family))
key[, label := factor(label, names(plan_cols))]

# ================================================================ Fig. 6
# ---- A. duracion de los episodios de zona 1
med <- median(DUR$dur_weeks); p90 <- quantile(DUR$dur_weeks, 0.9)
XMAX <- 30
pA <- ggplot(DUR[dur_weeks <= XMAX], aes(dur_weeks)) +
  annotate("rect", xmin = 0, xmax = 4, ymin = -Inf, ymax = Inf, fill = "#2c7fb8", alpha = 0.10) +
  geom_histogram(aes(y = after_stat(count / nrow(DUR))), binwidth = 1, boundary = 0,
                 fill = "grey55", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = c(med, p90), linetype = c("solid", "22"), linewidth = 0.4) +
  annotate("text", x = med + 0.6, y = Inf, vjust = 1.5, hjust = 0, size = 2.5, label = sprintf("median %.1f w", med)) +
  annotate("text", x = p90 + 0.6, y = Inf, vjust = 3.2, hjust = 0, size = 2.5, label = sprintf("90%% ≤ %.1f w", p90)) +
  annotate("text", x = 4.4, y = 0.22, hjust = 0, size = 2.4, colour = "#2c7fb8", label = "← 4-week detection window") +
  scale_x_continuous(breaks = seq(0, XMAX, 5), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Duration of zone 1 episode (weeks)", y = "Episodes", tag = "A",
       caption = sprintf("n = %s; %.1f%% longer than %d weeks not shown", format(nrow(DUR), big.mark = ","),
                         100 * mean(DUR$dur_weeks > XMAX), XMAX)) +
  theme_pub + theme(plot.caption = element_text(size = 6.5, colour = "grey30"))

# ---- B. cribado: planes que cumplen cada criterio
crit <- data.table(criterion = c("Median SP ≥ 0", "P(SP < 0) ≤ 0.20", "Detection ≥ 0.90", "All three"),
                   p = SCR[, c(mean(sp_median >= 0), mean(p_neg <= 0.2), mean(det4 >= THR), mean(adm))])
crit[, criterion := factor(criterion, rev(criterion))][, lim := criterion %in% c("Detection ≥ 0.90", "All three")]
pB <- ggplot(crit, aes(p, criterion, fill = lim)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * p)), hjust = -0.15, size = 2.6) +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#d7301f")) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
  labs(x = sprintf("Screened plans meeting the criterion (n = %s)", format(nrow(SCR), big.mark = ",")),
       y = NULL, tag = "B") +
  theme_pub + theme(panel.grid.major.y = element_blank())

# ---- C. frontera esfuerzo-deteccion por frecuencia
freq_lab <- c(monthly = "Monthly", fortnightly = "Fortnightly", weekly = "Weekly", twice = "Twice weekly")
G <- S[reference == FALSE][, freq := factor(freq_lab[freq], freq_lab)]
pts <- S[plan_id %in% c(OPT, ROB)][, lab := ifelse(plan_id == OPT, "O", "R")]
pC <- ggplot() +
  geom_hline(yintercept = THR, linetype = "22", linewidth = 0.3) +
  geom_point(data = G, aes(analyses_month, det4, colour = freq), size = 0.5, alpha = 0.5) +
  geom_step(data = FR[order(analyses_month)], aes(analyses_month, value), linewidth = 0.45) +
  geom_point(data = pts, aes(analyses_month, det4), shape = 8, size = 2.2) +
  geom_text(data = pts, aes(analyses_month, det4, label = lab), vjust = -0.9, size = 2.8, fontface = "bold") +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300)) +
  scale_colour_manual("Frequency", values = freq_cols, guide = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  coord_cartesian(ylim = c(0, 1.02)) +
  labs(x = "Laboratory analyses per month (log scale)", y = "Zone 1 episodes detected within 4 weeks", tag = "C") +
  theme_pub + theme(legend.position = c(0.99, 0.03), legend.justification = c(1, 0),
                    legend.background = element_rect(fill = alpha("white", 0.8), colour = NA))

# ---- D. momento del muestreo: 10 puntos fijos, semanal, dias rotatorios, sin muestras compuestas
D <- S[reference == FALSE & n == 10 & rotation == "fixed" & freq == "weekly" & day == "rot" & comp == "none" &
         moment %in% c("PRE", "H4", "END")]
D <- melt(D[, .(family, moment, `Detection` = det4, `Median SP` = sp_median)],
          id.vars = c("family", "moment"))
D[, moment := factor(moment, c("PRE", "H4", "END"))][, family := factor(family, names(fam_cols))]
pD <- ggplot(D, aes(moment, value, colour = family, group = family)) +
  geom_line(linewidth = 0.4) + geom_point(size = 1.6) +
  facet_wrap(~variable, scales = "free_y", ncol = 1, strip.position = "left") +
  scale_colour_manual("Ranking", values = fam_cols[c("CLUST", "G-FREE", "G-Z1")]) +
  scale_x_discrete(labels = c(H4 = "H3")) +   # 12:00 = 3 h despues del inicio (09:00); el codigo interno sigue siendo H4
  labs(x = "Time of sampling", y = NULL, tag = "D") +
  theme_pub + theme(strip.placement = "outside", legend.position = "bottom")

# ---- E. dia del muestreo: plan FDA y diseno del plan robusto en cada dia fijo de la semana
rob <- S[plan_id == ROB]
E <- rbind(S[family == "FDA" & day != "rot", .(plan = "FDA", day, det4)],
           S[reference == FALSE & family == rob$family & n == rob$n & rotation == rob$rotation & freq == rob$freq &
               moment == rob$moment & comp == rob$comp & day %in% c("Mon", "Tue", "Wed", "Thu", "Fri"),
             .(plan = "Robust design", day, det4)])
E[, day := factor(day, c("Mon", "Tue", "Wed", "Thu", "Fri"))]
pE <- ggplot(E, aes(day, det4, colour = plan, group = plan)) +
  geom_hline(yintercept = THR, linetype = "22", linewidth = 0.3) +
  geom_line(linewidth = 0.4) + geom_point(size = 1.8) +
  geom_text(aes(label = sprintf("%.0f", 100 * det4)), vjust = -0.9, size = 2.3, show.legend = FALSE) +
  scale_colour_manual(NULL, values = c(FDA = "#d7301f", `Robust design` = "black")) +
  scale_y_continuous(limits = c(0.4, 1.02), labels = scales::percent) +
  labs(x = "Day of sampling", y = "Detected within 4 weeks", tag = "E") +
  theme_pub + theme(legend.position = "bottom")

# ---- F. plan admisible mas barato de cada clasificacion
Fd <- S[adm == TRUE & reference == FALSE, .(a = min(analyses_month)), by = family]
Fd[, family := factor(family, Fd[order(a), family])][, model := family %in% c("CLUST", "G-FREE", "G-Z1")]
pF <- ggplot(Fd, aes(family, a, fill = family)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", a)), vjust = -0.4, size = 2.6) +
  annotate("text", x = 2, y = 66, label = "Model-based", size = 2.5, colour = "grey30") +
  annotate("text", x = 4.5, y = 66, label = "Random", size = 2.5, colour = "grey30") +
  scale_fill_manual(values = fam_cols) +
  scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0))) +
  labs(x = "Ranking of points", y = "Analyses per month of the\ncheapest admissible plan", tag = "F") +
  theme_pub

fig5 <- (pA | pB) / (pC | pD) / (pE | pF) + plot_layout(heights = c(0.8, 1.15, 0.9))

# ================================================================ Fig. 7
# ---- A. tabla de puntuacion: los tres criterios de admisibilidad y el esfuerzo mensual de cada plan
# (igual que R/make_fig7A_scorecard.R). Planes de referencia con dias rotatorios; la barra gris de la
# columna de deteccion abarca sus valores en cada dia fijo de la semana (lunes-viernes).
P <- key[S, on = "plan_id", nomatch = 0][, lab := as.character(label)]
P[, proposed := lab %in% c("Optimal", "Robust")]
P[, lab := factor(lab, rev(c("Optimal", "Robust", P[proposed == FALSE][order(-det4), lab])))]
sc_crit <- c("Detection within 4 weeks\n(≥ 90%)", "Median SP\n(≥ 0)", "P(SP < 0)\n(≤ 0.20)")
sc_L <- rbind(
  P[, .(lab, crit = sc_crit[1], v = det4,      ok = det4 >= THR,     thr = THR,  txt = sprintf("%.0f%%", 100 * det4))],
  P[, .(lab, crit = sc_crit[2], v = sp_median, ok = sp_median >= 0,  thr = 0,    txt = sprintf("%.1f", sp_median))],
  P[, .(lab, crit = sc_crit[3], v = p_neg,     ok = p_neg <= 0.20,   thr = 0.20, txt = sprintf("%.2f", p_neg))])
sc_L[, crit := factor(crit, sc_crit)]
sc_L[, ok := factor(ifelse(ok, "Meets criterion", "Fails criterion"), c("Meets criterion", "Fails criterion"))]
sc_D <- S[reference == TRUE & day != "rot", .(lo = min(det4), hi = max(det4)), by = .(lab = family)]
sc_D <- sc_D[lab %in% levels(P$lab)][, lab := factor(lab, levels(P$lab))][, crit := factor(sc_crit[1], sc_crit)]
sc_B <- data.table(crit = factor(sc_crit, sc_crit), lo = c(-0.07, -16, -0.07), hi = c(1.05, 45, 1.05))
p6A_crit <- ggplot(sc_L, aes(v, lab)) +
  geom_blank(data = sc_B, aes(x = lo, y = NULL), inherit.aes = FALSE) +
  geom_blank(data = sc_B, aes(x = hi, y = NULL), inherit.aes = FALSE) +
  geom_vline(aes(xintercept = thr), linetype = "22", linewidth = 0.35, colour = "grey20") +
  geom_segment(data = sc_D, aes(x = lo, xend = hi, y = lab, yend = lab), inherit.aes = FALSE,
               colour = "grey78", linewidth = 2.2, lineend = "round") +
  geom_point(aes(colour = ok, shape = ok), size = 2, stroke = 0.9) +
  geom_text(aes(label = txt), nudge_y = 0.36, size = 2.3, colour = "grey15") +
  facet_grid(. ~ crit, scales = "free_x") +
  scale_colour_manual(NULL, values = c("Meets criterion" = "#0072B2", "Fails criterion" = "#D55E00")) +
  scale_shape_manual(NULL, values = c("Meets criterion" = 16, "Fails criterion" = 4)) +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  labs(x = NULL, y = NULL, tag = "A") +
  theme_pub + theme(strip.text = element_text(size = 7.5, face = "bold", lineheight = 0.9),
                    panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
                    panel.spacing.x = unit(4, "mm"))
p6A_cost <- ggplot(P, aes(analyses_month, lab)) +
  geom_col(aes(fill = proposed), width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", analyses_month)), hjust = -0.15, size = 2.3, colour = "grey15") +
  scale_fill_manual(values = c(`TRUE` = "grey25", `FALSE` = "grey70")) +
  scale_x_continuous(limits = c(0, 85), breaks = c(0, 30, 60), expand = c(0, 0)) +
  facet_grid(. ~ "Analyses\nper month") +
  labs(x = NULL, y = NULL) +
  theme_pub + theme(strip.text = element_text(size = 7.5, face = "bold", lineheight = 0.9),
                    panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
                    axis.text.y = element_blank(), axis.ticks.y = element_blank())
p6A <- (p6A_crit + p6A_cost + plot_layout(widths = c(3, 0.75), guides = "collect")) &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# ---- B. robustez frente a la incertidumbre de los parametros
sc_lab <- c("base" = "Baseline", "mu-max-rt_P10" = "μ P10", "mu-max-rt_P90" = "μ P90",
            "maintenance-load_P10" = "Nm P10", "maintenance-load_P90" = "Nm P90",
            "random-load_P10" = "Nr P10", "random-load_P90" = "Nr P90", "p31_P10" = "t31 P10", "p31_P90" = "t31 P90")
B <- key[label %in% c("Optimal", "Robust", "FDA", "FDA-END", "SUL-MODEL")][RS, on = "plan_id", nomatch = 0]
B[, scenario := factor(sc_lab[scenario], sc_lab)][, label := droplevels(label)]
p6B <- ggplot(B, aes(scenario, det4, colour = label, shape = label, group = label)) +
  geom_hline(yintercept = THR, linetype = "22", linewidth = 0.3) +
  geom_line(linewidth = 0.3, alpha = 0.6) + geom_point(size = 1.8) +
  scale_colour_manual(NULL, values = plan_cols) +
  scale_shape_manual(NULL, values = c(Optimal = 16, Robust = 17, FDA = 18, `FDA-END` = 18, `SUL-MODEL` = 15)) +
  scale_y_continuous(limits = c(0.5, 1), labels = scales::percent) +
  labs(x = NULL, y = "Zone 1 episodes detected within 4 weeks", tag = "B") +
  theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# ---- C. compromiso: episodios de zona 1 frente a episodios largos (>= 26 semanas en un punto)
C <- key[S[, .(plan_id, det4)], on = "plan_id", nomatch = 0][LE[, .(plan_id, det_long)], on = "plan_id", nomatch = 0]
C[, label := factor(as.character(label), levels(P$lab))]   # mismo orden de filas que el panel A
CL <- melt(C, id.vars = c("plan_id", "label"), measure.vars = c("det4", "det_long"))
CL[, variable := factor(variable, c("det4", "det_long"),
                        c("Zone 1 episodes within 4 weeks", "Long episodes (≥ 26 weeks)"))]
p6C <- ggplot(C, aes(y = label)) +
  geom_segment(aes(x = det4, xend = det_long, yend = label), colour = "grey70", linewidth = 0.6) +
  geom_point(data = CL, aes(x = value, shape = variable, fill = variable), size = 2.2, stroke = 0.3) +
  scale_shape_manual(NULL, values = c(21, 24)) +
  scale_fill_manual(NULL, values = c("#2c7fb8", "#e6550d")) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Episodes detected", y = NULL, tag = "C") +
  guides(shape = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
  theme_pub + theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
                    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

fig6 <- wrap_elements(full = p6A) / (p6B | p6C) + plot_layout(heights = c(0.95, 1))

# ================================================================ guardar
save3 <- function(fig, name, W, H) {
  ggsave(file.path(OUT, paste0(name, ".png")), fig, width = W, height = H, units = "mm", dpi = 600)
  ggsave(file.path(OUT, paste0(name, ".tiff")), fig, width = W, height = H, units = "mm", dpi = 600, compression = "lzw")
  ggsave(file.path(OUT, paste0(name, ".pdf")), fig, width = W, height = H, units = "mm", device = cairo_pdf)
}
save3(fig5, "Fig6_detection_determinants", 174, 215)
save3(fig6, "Fig7_plan_comparison", 174, 190)

# valores representados, para cotejarlos con el texto
cat(sprintf("5A: n=%d median=%.2f P90=%.2f\n", nrow(DUR), med, p90)); print(crit); print(Fd[order(a)]); print(E)
print(C[order(label)])
