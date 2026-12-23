#!/usr/bin/env Rscript
# Fig. 5: analisis de conglomerados de los 104 agentes.
#   (A) Biplot del ACP, agentes coloreados por conglomerado HCPC, elipses envolventes por conglomerado y
#       flechas de las variables de salida.
#   (B) Dendrograma del agrupamiento jerarquico sobre componentes principales (ggtree).
# Reproduce el ACP/HCPC de scripts_R/analyze_final_clustering.R (FactoMineR: ACP escalado de las 8 salidas
# no constantes, HCPC sobre 4 componentes, Ward, k automatico, consolidacion k-means) a partir de
# agent_clustering_assignments.csv, y se detiene si el resultado difiere de los conglomerados publicados.
# Uso: Rscript make_fig5_clusters.R [ruta/a/agent_clustering_assignments.csv]
suppressPackageStartupMessages({
  library(FactoMineR); library(ggplot2); library(ggrepel); library(ggforce)
  library(ggtree); library(ape); library(patchwork); library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
ASSIGN <- if (length(args)) args[1] else
  file.path(Sys.getenv("VALIDATION_DIR", "../../validation"), "results_analysis", "results", "agent_clustering_assignments.csv")
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))),
                 error = function(e) ".")

a <- read.csv(ASSIGN)
vars <- c(avg_conc = "Average concentration",
          time_contam = "Time contaminated",
          max_time_contam = "Maximum consecutive\ntime contaminated",
          contacts = "Contacts with\ncontaminated agents",
          transfers = "Transfers to\nother agents",
          niches_contaminated = "Times colonised\nas a niche",
          from_product = "Introductions\nfrom fruit",
          from_zone4 = "Introductions\nfrom zone 4")
X <- a[, names(vars)]
rownames(X) <- paste0("who", a$who)

# ---- ACP y HCPC (las mismas llamadas que el script de analisis) ----
pca <- PCA(X, scale.unit = TRUE, graph = FALSE, ncp = ncol(X))
ev <- pca$eig[, 2]
cat(sprintf("PC1-4 variance: %s\n", paste(round(ev[1:4], 1), collapse = ", ")))  # v5.3: sin comprobacion fija
hc <- HCPC(PCA(X, scale.unit = TRUE, graph = FALSE, ncp = 4), nb.clust = -1, graph = FALSE)
final <- setNames(as.integer(hc$data.clust[rownames(X), "clust"]), rownames(X))
stopifnot(all(final == a$cluster))
tr <- hc$call$t$tree                      # arbol de Ward antes de la consolidacion k-means
k <- max(final)
cut <- cutree(tr, k = k)
moved <- names(cut)[sapply(names(cut), function(n) {
  tab <- table(final[names(cut)[cut == cut[n]]]); final[n] != as.integer(names(which.max(tab))) })]
cat(sprintf("PC1 %.1f%%, PC2 %.1f%%; k = %d; agents reassigned by consolidation: %s\n",
            ev[1], ev[2], k, paste(moved, collapse = ", ")))

ncl <- table(final)
lev <- sprintf("%s (n = %d)", names(ncl), as.integer(ncl))
lab_of <- function(cl) factor(lev[cl], levels = lev)
# paleta Okabe-Ito (apta para daltonicos)
pal <- setNames(c("#E69F00", "#999999", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")[seq_along(lev)], lev)

theme_pub <- theme_classic(base_size = 9) +
  theme(axis.line = element_line(linewidth = 0.35), axis.ticks = element_line(linewidth = 0.35),
        axis.text = element_text(colour = "grey20"), plot.tag = element_text(face = "bold", size = 11))

# ---- (A) biplot del ACP con elipses envolventes ----
ind <- data.frame(PC1 = pca$ind$coord[, 1], PC2 = pca$ind$coord[, 2], cl = lab_of(final))
v <- as.data.frame(pca$var$coord[, 1:2]); names(v) <- c("PC1", "PC2")
sc <- 0.85 * min(max(abs(ind$PC1)) / max(abs(v$PC1)), max(abs(ind$PC2)) / max(abs(v$PC2)))
v <- v * sc; v$lab <- vars[rownames(pca$var$coord)]
# flechas y puntos entran en la capa de etiquetas con etiqueta vacia, para que las etiquetas eviten ambos
arrow_pts <- do.call(rbind, lapply(seq_len(nrow(v)), function(i) {
  t <- seq(0.15, 1, length.out = 25); data.frame(x = v$PC1[i] * t, y = v$PC2[i] * t, lab = "") }))
# Las dos flechas superiores del abanico de persistencia no dejan sitio a etiquetas repelidas: se colocan a mano
man <- rownames(v) %in% c("time_contam", "niches_contaminated")
man_df <- data.frame(x0 = v$PC1[man], y0 = v$PC2[man], x = 6.85, y = c(-0.05, -0.62),
                     lab = c("Time contaminated", "Times colonised as a niche"))
rep_df <- rbind(data.frame(x = v$PC1, y = v$PC2, lab = ifelse(man, "", v$lab)),
                data.frame(x = ind$PC1, y = ind$PC2, lab = ""), arrow_pts)

pA <- ggplot() +
  geom_hline(yintercept = 0, linetype = "22", linewidth = 0.3, colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.3, colour = "grey70") +
  geom_mark_ellipse(data = ind, aes(PC1, PC2, fill = cl, colour = cl), alpha = 0.12, linewidth = 0.45,
                    expand = unit(2.2, "mm"), tol = 0.001, show.legend = FALSE) +
  geom_segment(data = v, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.4, colour = "grey20") +
  geom_label_repel(data = rep_df, aes(x, y, label = lab), size = 2.15, colour = "grey10", lineheight = 0.85,
                   fill = alpha("white", 0.8), linewidth = 0, label.padding = 0.1,
                   box.padding = 0.25, point.padding = 0.35, force = 4, force_pull = 0.5, min.segment.length = 0.3,
                   segment.colour = "grey50", segment.size = 0.25, max.overlaps = Inf, seed = 11) +
  geom_segment(data = man_df, aes(x = x0 + 0.12, y = y0, xend = x - 0.05, yend = y),
               linewidth = 0.25, colour = "grey50") +
  geom_label(data = man_df, aes(x, y, label = lab), size = 2.15, colour = "grey10", hjust = 0,
             fill = alpha("white", 0.8), linewidth = 0, label.padding = unit(0.1, "lines")) +
  # los puntos se dibujan al final para que ninguna etiqueta tape un agente
  geom_point(data = ind, aes(PC1, PC2, fill = cl), shape = 21, size = 2.1, stroke = 0.3, colour = "black") +
  scale_fill_manual(values = pal, name = "Cluster", drop = FALSE) +
  scale_colour_manual(values = pal, guide = "none") +
  coord_equal(xlim = c(-2.2, 10.8), ylim = c(-3.2, 9.7), expand = FALSE) +
  labs(x = sprintf("PC1 (%.1f%%)", ev[1]), y = sprintf("PC2 (%.1f%%)", ev[2]), tag = "A") +
  theme_pub +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 2.4))) +
  theme(legend.position = "bottom", legend.key.size = unit(3.6, "mm"), legend.text = element_text(size = 7.5),
        legend.title = element_text(size = 8, face = "bold"), legend.margin = margin(0, 0, 0, 0))

# ---- (B) dendrograma (ggtree) ----
ph <- as.phylo(tr)
ph$edge.length <- ph$edge.length * 2      # ape divide por dos las alturas de hclust; se restaura la ganancia de inercia de Ward
# color de las ramas: conglomerado del corte de Ward (conglomerado final mayoritario de cada grupo del corte)
cut_to_final <- sapply(split(final[names(cut)], cut), function(z) as.integer(names(which.max(table(z)))))
grp <- lapply(seq_len(k), function(g) names(cut)[cut == g]); names(grp) <- lev[cut_to_final]
tips <- data.frame(label = names(final), cl = lab_of(final))

H <- max(tr$height)
hcut <- mean(sort(tr$height, decreasing = TRUE)[c(k - 1, k)])   # altura entre los cortes k-1 y k
# ggtree rectangular (x = profundidad desde la raiz, 0..H), girado para que la raiz quede arriba y el eje
# vertical muestre la altura de fusion (H - profundidad), como en un dendrograma estandar.
pB <- ggtree(ph, linewidth = 0.4, ladderize = FALSE) %<+% tips
d <- pB$data %>% filter(isTip) %>% mutate(cl_num = final[label])
Htip <- max(d$x)
# Una rama toma el color de su conglomerado solo si queda entera por debajo del corte (altura de fusion del
# padre < corte); las ramas por encima del corte son grises. El conglomerado de una rama es el del grupo del
# corte de Ward de sus hojas.
td <- pB$data
td$px <- td$x[match(td$parent, td$node)]
tip_grp <- setNames(names(grp)[match(cut[td$label[td$isTip]], seq_len(k))], td$label[td$isTip])
first_tip <- sapply(td$node, function(n) {
  if (td$isTip[td$node == n]) return(td$label[td$node == n])
  o <- tidytree::offspring(tidytree::as_tibble(ph), n, tiponly = TRUE); o$label[1] })
td$egrp <- ifelse((Htip - td$px) < hcut, tip_grp[first_tip], "0")
pB$data$egrp <- factor(td$egrp, levels = c(lev, "0"))
pB$mapping$colour <- quote(egrp)
lab_pos <- d %>% group_by(cl_num) %>% summarise(y = mean(y), .groups = "drop") %>%
  mutate(cl = lab_of(cl_num))
pB <- pB +
  geom_vline(xintercept = Htip - hcut, linetype = "22", linewidth = 0.35, colour = "grey45") +
  geom_tippoint(aes(fill = cl), shape = 21, size = 1.0, stroke = 0.2, colour = "black", show.legend = FALSE) +
  geom_text(data = lab_pos, aes(x = Htip + 0.07 * H, y = y, label = cl_num, colour = cl),
            inherit.aes = FALSE, size = 2.6, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(pal, "0" = "grey35"), guide = "none", na.value = "grey35") +
  scale_fill_manual(values = pal) +
  scale_x_reverse(name = "Height (gain in within-cluster inertia)", breaks = Htip - seq(0, 2.5, 0.5),
                  labels = format(seq(0, 2.5, 0.5), nsmall = 1), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(expand = expansion(add = 1)) +
  coord_flip(clip = "off") +
  labs(tag = "B") +
  theme_pub +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        axis.title.x = element_blank(), axis.title.y = element_text(size = 8.5))

fig <- (pA | pB) + plot_layout(widths = c(1.3, 1), guides = "collect") &
  theme(legend.position = "bottom", plot.margin = margin(2, 4, 2, 2))
for (ext in c("png", "tiff")) {
  f <- file.path(here, paste0("Fig5_cluster_analysis.", ext))
  if (ext == "tiff") ggsave(f, fig, width = 190, height = 112, units = "mm", dpi = 600, compression = "lzw")
  else ggsave(f, fig, width = 190, height = 112, units = "mm", dpi = 600)
}
ggsave(file.path(here, "Fig5_cluster_analysis.pdf"), fig, width = 190, height = 112, units = "mm")
cat("OK", here, "\n")
