#!/usr/bin/env Rscript
# =============================================================================
# AGRUPAMIENTO JERARQUICO DE LOS AGENTES (Tabla 5 de Sullivan et al. 2021).
#   - Cada agente se describe con 9 de las 10 variables continuas de Sullivan (mediana de las 1000
#     iteraciones). LIMITACION DOCUMENTADA: el modelo no distingue "nichos temporales formados" (nichos
#     transitorios en superficies limpiables) de "veces que un nicho se contamina" (z-niches-established =
#     veces que un sitio NO limpiable se contamina por primera vez); solo se implementa lo segundo. Se
#     documenta de forma explicita en lugar de inventar una metrica nueva no verificada en el modelo.
#   - ACP (FactoMineR), conservando dimensiones hasta >= 80 % de varianza acumulada.
#   - HCPC (agrupamiento jerarquico sobre componentes principales, FactoMineR).
#
# Entrada: ../results_raw/final_validation.csv (1000 iteraciones)
#          ../data_real/sampling_point_categories.csv (relacion who -> categoria)
# Salidas: ../results_analysis/results/table5_clustering.csv (perfil medio por conglomerado + n por zona)
#          ../results_analysis/results/agent_clustering_assignments.csv
#          ../results_analysis/figures/fig_cluster_scree.png, fig_cluster_pca.png, fig_cluster_dendro.png
# =============================================================================
suppressPackageStartupMessages({library(FactoMineR); library(factoextra)
  library(dplyr); library(tidyr); library(stringr); library(ggplot2)})
ad <- tryCatch(dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(FALSE),value=TRUE)))),error=function(e)".")
setwd(ad)
# Rutas relativas a la carpeta de ESTE script (validation/scripts_R).
# Cada una se puede cambiar con una variable de entorno.
BS_CSV   <- Sys.getenv("BS_CSV",   file.path("..","results_raw","final_validation.csv"))
CATS_CSV <- Sys.getenv("CATS_CSV", file.path("..","data_real","sampling_point_categories.csv"))
OUT_BASE <- Sys.getenv("FINAL_OUT", file.path("..","results_analysis"))
OUT_R <- file.path(OUT_BASE,"results"); OUT_F <- file.path(OUT_BASE,"figures")
dir.create(OUT_R, showWarnings=FALSE, recursive=TRUE); dir.create(OUT_F, showWarnings=FALSE, recursive=TRUE)

read_bs <- function(f){ raw<-readLines(f); hi<-grep('^"\\[run number\\]"',raw)[1]
  read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE) }
d <- read_bs(BS_CSV)
message(sprintf("Iterations: %d", nrow(d)))
parse_nl <- function(cell){ cell<-str_replace_all(cell,"[\\[\\]\"]",""); str_trim(cell) }
parse_num <- function(cell){ suppressWarnings(as.numeric(str_split(parse_nl(cell),"\\s+")[[1]])) }
parse_str <- function(cell){ str_split(parse_nl(cell),"\\s+")[[1]] }

who  <- parse_num(d[["agents-who"]][1])
item <- parse_str(d[["agents-item"]][1])
zcat <- parse_num(d[["agents-zcat"]][1])
nag  <- length(who)
message(sprintf("Agents: %d", nag))

# 9 de las 10 salidas de Sullivan (ver la limitacion documentada arriba)
vars <- c(avg_conc="cl-avgconc", time_contam="cl-time", max_time_contam="cl-maxtime",
          contacts="cl-contacts", transfers="cl-transfers", niches_contaminated="cl-niches",
          from_product="cl-food", from_zone4="cl-zone4", from_random="cl-random")

feat <- matrix(NA, nrow=nag, ncol=length(vars), dimnames=list(NULL, names(vars)))
for (k in seq_along(vars)){
  col <- vars[[k]]
  m <- t(sapply(seq_len(nrow(d)), function(i) parse_num(d[[col]][i])))  # iteracion x agente
  feat[,k] <- apply(m, 2, median, na.rm=TRUE)
}
feat <- as.data.frame(feat)
feat$who <- who; feat$item <- item; feat$zcat <- zcat

if (file.exists(CATS_CSV)){
  cats <- read.csv(CATS_CSV)
  cmap <- cats %>% distinct(agent_who, category)
  feat <- feat %>% left_join(cmap, by=c("who"="agent_who"))
}
feat$category <- ifelse(is.na(feat$category), paste0("[", feat$item, "]"), feat$category)

X <- feat[, names(vars)]
keep <- sapply(X, function(c) sd(c, na.rm=TRUE) > 0)
if (any(!keep)) message("Constant variables dropped: ", paste(names(vars)[!keep], collapse=", "))
X <- X[, keep, drop=FALSE]
rownames(X) <- paste0("who", feat$who)

pca <- PCA(X, scale.unit=TRUE, graph=FALSE, ncp=ncol(X))
eig <- pca$eig
ncp <- which(eig[,3] >= 80)[1]; if (is.na(ncp)) ncp <- ncol(X)
cat(sprintf("\n== PCA: %d dimensions for >=80%% variance (cum=%.1f%%) ==\n", ncp, eig[ncp,3]))
print(round(eig[1:min(nrow(eig),6), , drop=FALSE], 2))

ggsave(file.path(OUT_F,"fig_cluster_scree.png"),
       fviz_screeplot(pca, addlabels=TRUE) + labs(title="Sullivan-style Fig. 5 - Scree plot (PCA of agents)"),
       width=7, height=4.5, dpi=120)
ggsave(file.path(OUT_F,"fig_cluster_pca.png"),
       fviz_pca_biplot(pca, repel=TRUE, label="var",
                       col.ind=feat$category, title="PCA of agents (colour = category)"),
       width=9, height=6.5, dpi=120)

pca_k <- PCA(X, scale.unit=TRUE, graph=FALSE, ncp=ncp)
hc <- HCPC(pca_k, nb.clust=-1, graph=FALSE)
feat$cluster <- as.integer(hc$data.clust$clust)
k <- max(feat$cluster)
cat(sprintf("\n== HCPC: %d clusters (automatic optimal number) ==\n", k))
print(table(cluster=feat$cluster))

out <- feat %>% select(who, item, zcat, category, cluster, all_of(names(X))) %>% arrange(cluster, who)
write.csv(out, file.path(OUT_R,"agent_clustering_assignments.csv"), row.names=FALSE)

# ---- TABLA 5 al estilo de Sullivan: perfil medio por conglomerado + tamano por zona ----
zone_lab <- c("1"="Zone 1","2"="Zone 2","3"="Zone 3")
prof <- feat %>% group_by(cluster) %>%
  summarise(n=n(), across(all_of(names(X)), ~round(mean(.x),2)), .groups="drop")
size_by_zone <- feat %>% mutate(zone_lab=zone_lab[as.character(zcat)]) %>%
  count(cluster, zone_lab) %>% pivot_wider(names_from=zone_lab, values_from=n, values_fill=0)
size_by_cat <- feat %>% count(cluster, category) %>% arrange(cluster, desc(n))

table5 <- prof %>% left_join(size_by_zone, by="cluster")
cat("\n===== Sullivan-style TABLE 5: mean profile per cluster (9/10 outcomes) + size per zone =====\n")
print(as.data.frame(table5), row.names=FALSE)
write.csv(table5, file.path(OUT_R,"table5_clustering.csv"), row.names=FALSE)
write.csv(size_by_cat, file.path(OUT_R,"table5_clustering_by_category.csv"), row.names=FALSE)

sink(file.path(OUT_R,"agent_clustering_dim_desc.txt"))
cat("=== Variables defining each PCA DIMENSION ===\n"); print(dimdesc(pca_k, axes=1:ncp))
cat("\n=== Variables defining each CLUSTER (HCPC quanti) ===\n"); print(hc$desc.var$quanti)
sink()

png(file.path(OUT_F,"fig_cluster_dendro.png"), width=1100, height=650, res=120)
p_dend <- tryCatch(fviz_dend(hc, show_labels=FALSE, rect=TRUE, main=sprintf("Sullivan-style figure - HCPC: %d clusters of agents", k)),
                   error=function(e) fviz_dend(hc, show_labels=FALSE, rect=FALSE, main=sprintf("Sullivan-style figure - HCPC: %d clusters of agents", k)))
print(p_dend)
dev.off()

cat(sprintf("\nOK - %s/table5_clustering*.csv, agent_clustering_assignments.csv, %s/fig_cluster_*.png\n", OUT_R, OUT_F))
