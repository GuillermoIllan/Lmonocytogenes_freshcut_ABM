# Figuras del analisis. Rotulos en ingles; se guardan en PDF y PNG en results/figures/.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

FAMILY_COLS <- c(`G-LIBRE` = "#1b6ca8", `G-Z1` = "#5aa9e6", CLUST = "#2a9d8f", ZPROP = "#e9c46a", RAND = "#b8b8b8",
                 FDA = "#d62828", `FDA-END` = "#f4a3a3", `MIN-ES` = "#6a040f", `SUL-Z3` = "#f77f00", `SUL-RAND` = "#8d99ae", `SUL-MODEL` = "#7b2cbf")
METRIC_LAB <- c(det4 = "Zone-1 episodes detected within 4 weeks", p_neg = "P(SP < 0 | zone 1 contaminated)",
                sp_median = "Median SP (rounds with contamination)", p_zero = "P(no positive | zone 1 contaminated)",
                ind = "Zone-1 episodes detected indirectly")

save_fig <- function(p, name, w = 180, h = 120) {
  dir.create(P$figures, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("pdf", "png")) ggsave(file.path(P$figures, paste0(name, ".", ext)), p, width = w, height = h, units = "mm", dpi = 300)
}

theme_plan <- function() theme_bw(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

# mark: vector con nombres opcional plan_id -> etiqueta (p. ej., los planes seleccionados), dibujados como estrellas.
fig_frontier <- function(S, metric, cr = CRITERIA, mark = NULL) {
  d <- S[!is.na(get(metric))]
  fr <- frontier(d[reference == FALSE], metric, higher = metric != "p_neg" && metric != "p_zero")
  thr <- switch(metric, det4 = cr$det4_min, p_neg = cr$p_neg_max, sp_median = cr$sp_min, NA)
  mk <- if (length(mark)) d[plan_id %in% names(mark)][, lab := mark[plan_id]] else NULL
  ggplot(d, aes(analyses_month, .data[[metric]])) +
    geom_point(data = d[reference == FALSE], aes(colour = family), size = 0.5, alpha = 0.35) +
    geom_step(data = fr, colour = "black", linewidth = 0.4) +
    geom_point(data = d[reference == TRUE], aes(fill = family), shape = 23, size = 2.2) +
    { if (!is.na(thr)) geom_hline(yintercept = thr, linetype = 2, linewidth = 0.3) } +
    { if (!is.null(mk)) list(geom_point(data = mk, shape = 8, size = 3, colour = "black"),
                             geom_text(data = mk, aes(label = lab), hjust = -0.15, vjust = 1.2, size = 2.6)) } +
    scale_x_log10() + scale_colour_manual(values = FAMILY_COLS) + scale_fill_manual(values = FAMILY_COLS) +
    labs(x = "Laboratory analyses per month (log scale)", y = METRIC_LAB[[metric]], colour = "Ranking", fill = "Reference") +
    theme_plan() + theme(legend.box = "vertical") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1)), fill = guide_legend(nrow = 1))
}

# Distribucion entre semillas del SP medio (rondas con y > 0), como en Sullivan et al. (2021).
# P: tabla por semilla (plan_id, lab, mean_sp_y).
fig_sp_sullivan <- function(P) {
  ggplot(P, aes(reorder(lab, mean_sp_y, median, na.rm = TRUE), mean_sp_y)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_boxplot(outlier.size = 0.3, width = 0.6) + coord_flip() +
    labs(x = NULL, y = "Mean SP per seed (rounds with contamination in U)") + theme_plan()
}

# Tiempo hasta el primer positivo en el punto de los episodios largos. curves: plan_id, lab, week, F.
fig_long <- function(curves) {
  ggplot(curves, aes(week, F, colour = lab)) + geom_step() + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Weeks since the start of the long episode", y = "Cumulative probability of a positive at the point",
         colour = NULL) + theme_plan() + guides(colour = guide_legend(ncol = 2))
}

fig_sp_moment <- function(S) {
  d <- S[reference == FALSE & comp == "none" & freq == "weekly" & day == "rot"]
  d[, moment := factor(moment, c("PRE", "H4", "END"))]
  ggplot(d, aes(factor(n), sp_median, colour = moment)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_pointrange(aes(ymin = sp_lo, ymax = sp_hi), position = position_dodge(0.6), size = 0.2) +
    facet_wrap(~ paste(family, rotation), nrow = 2) +
    labs(x = "Points per round", y = "Median SP (2.5-97.5 percentiles across seeds)", colour = "Moment") +
    theme_plan()
}

fig_ttd <- function(curves, labels) {
  d <- curves[plan_id %in% names(labels)]
  d[, lab := labels[plan_id]]
  ggplot(d, aes(week, F, colour = lab)) + geom_step() +
    geom_hline(yintercept = 0.9, linetype = 2, linewidth = 0.3) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Weeks since the start of the zone-1 episode", y = "Cumulative probability of direct detection", colour = NULL) +
    theme_plan() + guides(colour = guide_legend(ncol = 2))
}

fig_convergence <- function(se) {
  d <- melt(se, id.vars = c("plan", "N"), measure.vars = c("se_sp", "se_p_neg", "se_det4"))
  d[, variable := factor(variable, c("se_sp", "se_p_neg", "se_det4"),
                         c("Median SP (SP units)", "P(SP < 0 | zone 1)", "Detected within 4 weeks"))]
  ggplot(d, aes(N, value, group = plan)) + geom_line(alpha = 0.3) +
    facet_wrap(~ variable, scales = "free_y") +
    labs(x = "Number of evaluation seeds", y = "Bootstrap standard error") + theme_plan()
}
