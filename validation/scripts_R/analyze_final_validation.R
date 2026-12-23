#!/usr/bin/env Rscript
# =============================================================================
# VALIDACION PREDICTIVA FINAL (al estilo de las Tablas 3/4 de Sullivan et al. 2021).
# Columnas con el mismo formato que el articulo:
#   MODELO:    media | mediana | P5 | P95 | P99 | maximo
#   OBSERVADO: n analizadas | n positivas | probabilidad de contaminacion | IC 5 % | IC 95 % (Wilson)
# Se anade una columna con Chi2/Fisher + Bonferroni (Sullivan no lo hace en sus Tablas 3/4, pero ya se
# habia validado en este proyecto y da mas rigor).
#
# Por CATEGORIA (equipos, conjunto + las 3 campanas reales) y por ZONA x LIMPIEZA (incluida la zona 3
# combinada con el suelo). A diferencia de Sullivan, aqui SI se valida la zona 1 (su estudio no tenia
# datos historicos de zona 1).
#
# Entrada: ../results_raw/final_validation.csv (1000 iteraciones, meseta, prior de Fan et al. 2023)
#          ../data_real/data_real_sampling_cut-fruits.xlsx
# Salidas: ../results_analysis/results/table3_validation_by_category.csv (conjunto)
#          ../results_analysis/results/table3_validation_by_category_M{1,2,3}.csv (por campana)
#          ../results_analysis/results/table_supp_validation_by_zone.csv (zona x limpieza + Z3+suelo)
#          ../results_analysis/results/table_violin_validation_by_zone.csv (tests de la figura de violines)
#          ../results_analysis/figures/fig_table3_category.png, fig_supp_zone.png,
#          fig_violin_validation_by_zone.png
# =============================================================================
suppressPackageStartupMessages({library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(stringr)})
ad <- tryCatch(dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(FALSE),value=TRUE)))),error=function(e)".")
setwd(ad)
# Rutas relativas a la carpeta de ESTE script (validation/scripts_R).
# Cada una se puede cambiar con una variable de entorno.
BS_CSV   <- Sys.getenv("BS_CSV",   file.path("..","results_raw","final_validation.csv"))
OUT_BASE <- Sys.getenv("FINAL_OUT", file.path("..","results_analysis"))
OUT_R <- file.path(OUT_BASE,"results"); OUT_F <- file.path(OUT_BASE,"figures")
dir.create(OUT_R, showWarnings=FALSE, recursive=TRUE); dir.create(OUT_F, showWarnings=FALSE, recursive=TRUE)
REAL <- normalizePath(Sys.getenv("REAL_XLSX",
          file.path("..","data_real","data_real_sampling_cut-fruits.xlsx")))
FLOOR_PTS <- c(5,23,24,31,36)

wilson <- function(x,n,conf=.95){ if(n==0) return(c(lo=NA,hi=NA)); z<-qnorm(1-(1-conf)/2); ph<-x/n
  d<-1+z^2/n; c<-(ph+z^2/(2*n))/d; h<-z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/d; c(lo=100*(c-h),hi=100*(c+h)) }
stat_test <- function(rp, rn, mprev){
  mp <- round(mprev/100*rn); mp<-max(0,min(rn,mp))
  m <- matrix(c(rp, rn-rp, mp, rn-mp), nrow=2, byrow=TRUE)
  if (any(rowSums(m)==0)) return(c(p=1, test="deg"))
  use_f <- any(suppressWarnings(chisq.test(m)$expected) < 5)
  if (use_f) c(p=fisher.test(m)$p.value, test="Fisher") else c(p=suppressWarnings(chisq.test(m,correct=TRUE))$p.value, test="Chi2")
}
# Tablas 3/4 de Sullivan: media, mediana, P5, P95, P99, maximo
qsum <- function(v){ v<-v[!is.na(v)]
  c(mean=mean(v), median=unname(quantile(v,.50)), p5=unname(quantile(v,.05)),
    p95=unname(quantile(v,.95)), p99=unname(quantile(v,.99)), max=max(v)) }
norm_cat <- function(x){
  x <- as.character(x)
  x[x %in% c("drain-long","drain-long-in","drain-in")] <- "drain"
  x[x == "squeegee"] <- "cleaning-tool"
  x[x == "basket"]   <- "box"
  # el punto 49 (tolva de la envasadora) es "mixer" en los datos reales pero lo representa un agente "misc"
  # en el modelo; sin esto, sus 4 muestras (1 positiva) no tendrian categoria en el modelo y se perderian
  x[x == "mixer"]    <- "misc"
  x
}

# ---- MODELO: lectura del CSV de BehaviorSpace (final_validation, 1000 iteraciones) ----
raw <- readLines(BS_CSV)
hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
message(sprintf("Model replicates (final predictive validation): %d", nrow(d)))
parse_num <- function(cell){ c<-str_replace_all(cell,"[\\[\\]\"]",""); suppressWarnings(as.numeric(str_split(str_trim(c),"\\s+")[[1]])) }
parse_str <- function(cell){ c<-str_replace_all(cell,"[\\[\\]\"]",""); str_split(str_trim(c),"\\s+")[[1]] }

# =============================================================================
# TABLAS 3/4 - POR CATEGORIA DE EQUIPO
# =============================================================================
cat_names <- parse_str(d[["val-cat-names"]][1])
grp <- norm_cat(cat_names)

real_all <- read_excel(REAL) %>%
  transmute(sampling_number=as.integer(sampling_number),
            category=as.character(category), pos=as.integer(lm_detection)) %>%
  filter(!is.na(category))
real_all$category <- norm_cat(real_all$category)
stopifnot(nrow(real_all) == 254)
real_stream <- function(samp=NULL){
  df <- if(is.null(samp)) real_all else filter(real_all, sampling_number==samp)
  df %>% group_by(category) %>%
    summarise(real_n=n(), real_pos=sum(pos), .groups="drop") %>% rowwise() %>%
    mutate(real_prob=real_pos/real_n, real_lo=wilson(real_pos,real_n)["lo"],
           real_hi=wilson(real_pos,real_n)["hi"]) %>% ungroup()
}

model_stream_cat <- function(ncol, poscol){
  prev_by_run <- lapply(seq_len(nrow(d)), function(i){
    nlist <- parse_num(d[[ncol]][i]); plist <- parse_num(d[[poscol]][i])
    ifelse(nlist>0, plist/nlist, NA) })   # proporcion [0,1], como en Sullivan (probabilidad de contaminacion)
  M <- do.call(rbind, prev_by_run); colnames(M) <- cat_names
  Mn <- sapply(unique(grp), function(g){ cols<-which(grp==g)
    if(length(cols)==1) M[,cols] else rowMeans(M[,cols,drop=FALSE], na.rm=TRUE) })
  colnames(Mn) <- unique(grp)
  mc <- lapply(colnames(Mn), function(g){ v<-Mn[,g]; v<-v[!is.na(v)]
    if(!length(v)) return(NULL)
    q<-qsum(v); tibble(category=g, model_mean=q["mean"], model_median=q["median"],
      model_p5=q["p5"], model_p95=q["p95"], model_p99=q["p99"], model_max=q["max"]) })
  list(tab=bind_rows(mc), cats=colnames(Mn))
}

compare_cat <- function(real_cat, model_cat, cats_mod, label, csv_out){
  comp <- inner_join(real_cat, model_cat, by="category")
  bonf <- 0.05 / max(1,nrow(comp))
  comp <- comp %>% mutate(overlap=(real_lo<=100*model_p95)&(real_hi>=100*model_p5))
  comp$test <- NA_character_; comp$p_value <- NA_real_
  for (i in seq_len(nrow(comp))){ r<-stat_test(comp$real_pos[i],comp$real_n[i],100*comp$model_mean[i])
    comp$p_value[i]<-as.numeric(r["p"]); comp$test[i]<-r["test"] }
  comp <- comp %>% mutate(not_sig=is.na(p_value)|p_value>=bonf,
    verdict=ifelse(overlap&not_sig,"COMPATIBLE",ifelse(overlap|not_sig,"PARTIAL","DIVERGE")),
    across(c(model_mean,model_median,model_p5,model_p95,model_p99,model_max,real_prob,real_lo,real_hi),~round(.x,3)),
    p_value=signif(p_value,3), stream=label) %>% arrange(desc(real_n))
  out <- comp %>% select(stream,category,
    model_mean,model_median,model_p5,model_p95,model_p99,model_max,
    real_n_tested=real_n,real_n_positive=real_pos,real_probability=real_prob,
    real_5CI=real_lo,real_95CI=real_hi,overlap,test,p_value,verdict)
  cat(sprintf("\n===== Sullivan-style TABLE 3/4 - BY CATEGORY [%s] =====\n", label))
  print(as.data.frame(out), row.names=FALSE)
  write.csv(out, csv_out, row.names=FALSE)
  cat(sprintf("[%s] Categories: %d | Bonferroni=%.4f | COMPATIBLE %d | PARTIAL %d | DIVERGE %d\n",
    label, nrow(comp), bonf, sum(comp$verdict=="COMPATIBLE"), sum(comp$verdict=="PARTIAL"), sum(comp$verdict=="DIVERGE")))
  out
}

# ---- CATEGORIA "floor": el suelo NO es un agente de equipo (es una capa de parches), asi que su
#      prevalencia en el modelo sale del muestreo de parches (val-floor-prev), no de val-cat. Antes y
#      despues se ponderan por el n real de suelo en cada estado de limpieza (6 antes, 4 despues). Solo se
#      anade al conjunto: por campana hay 1-2 muestras por celda y el modelo no registraba POST en las
#      campanas 2/3, asi que el suelo por campana se valida en la tabla por zona (Z3-FLOOR). ----
floor_real <- read_excel(REAL) %>%
  transmute(category=norm_cat(as.character(category)), clean=as.integer(cleaning_disinfection)) %>%
  filter(category=="floor")
floor_model_row <- NULL
if (nrow(floor_real) > 0){
  n0 <- sum(floor_real$clean==0); n1 <- sum(floor_real$clean==1)
  mfloor_p <- function(c) as.numeric(d[[sprintf("val-floor-prev 3 %d", c)]]) / 100  # proporcion [0,1]
  floor_run <- (mfloor_p(0)*n0 + mfloor_p(1)*n1) / (n0+n1)
  q <- qsum(floor_run)
  floor_model_row <- tibble(category="floor", model_mean=q["mean"], model_median=q["median"],
    model_p5=q["p5"], model_p95=q["p95"], model_p99=q["p99"], model_max=q["max"])
}

streams <- list(
  list(lab="pooled", ncol="val-cat-n",        poscol="val-cat-pos",        samp=NULL, csv=file.path(OUT_R,"table3_validation_by_category.csv")),
  list(lab="M1",     ncol="val-cat-n-camp 1", poscol="val-cat-pos-camp 1", samp=1,    csv=file.path(OUT_R,"table3_validation_by_category_M1.csv")),
  list(lab="M2",     ncol="val-cat-n-camp 2", poscol="val-cat-pos-camp 2", samp=2,    csv=file.path(OUT_R,"table3_validation_by_category_M2.csv")),
  list(lab="M3",     ncol="val-cat-n-camp 3", poscol="val-cat-pos-camp 3", samp=3,    csv=file.path(OUT_R,"table3_validation_by_category_M3.csv")))
all_cat <- list()
for (s in streams){
  ms <- model_stream_cat(s$ncol, s$poscol)
  rc <- real_stream(s$samp)
  if (s$lab == "pooled" && !is.null(floor_model_row)){
    ms$tab <- bind_rows(ms$tab, floor_model_row); ms$cats <- c(ms$cats, "floor")   # se anade el suelo a partir del muestreo de parches
  } else {
    rc <- rc %>% filter(category != "floor")   # suelo por campana -> ver la tabla por zona (Z3-FLOOR)
  }
  all_cat[[s$lab]] <- compare_cat(rc, ms$tab, ms$cats, s$lab, s$csv)
}
combined_cat <- bind_rows(all_cat)
write.csv(combined_cat, file.path(OUT_R,"table3_validation_by_category_all.csv"), row.names=FALSE)

pooled <- all_cat[["pooled"]]
if (!is.null(pooled)){
  pd <- pooled %>% mutate(category=factor(category, levels=rev(category)))
  p <- ggplot(pd, aes(y=category)) +
    geom_linerange(aes(xmin=100*model_p5,xmax=100*model_p95), linewidth=5, alpha=.35, colour="#2c7fb8") +
    geom_point(aes(x=100*model_median), colour="#2c7fb8", size=2.5) +
    geom_errorbar(aes(xmin=real_5CI,xmax=real_95CI), width=.3, colour="#d95f02", linewidth=.7, orientation="y") +
    geom_point(aes(x=100*real_probability), colour="#d95f02", size=2.5, shape=17) +
    labs(title="Sullivan-style Table 3/4 - validation by category (POOLED, 1000 iterations)",
         subtitle=sprintf("observed (orange, 95%% Wilson CI) vs model (blue, p5-p95) | COMPATIBLE %d/%d",
                          sum(pooled$verdict=="COMPATIBLE"), nrow(pooled)),
         x="Probability of contamination (%)", y=NULL) + theme_bw(base_size=11)
  ggsave(file.path(OUT_F,"fig_table3_category.png"), p, width=9, height=6, dpi=120)
}

# =============================================================================
# TABLA SUPLEMENTARIA - POR ZONA x LIMPIEZA (+ zona 3 combinada con el suelo)
# =============================================================================
rd <- read_excel(REAL) %>%
  transmute(zone=as.integer(processing_sampling_zone), clean=as.integer(cleaning_disinfection),
            pt=as.integer(sampling_point_number), pos=as.integer(lm_detection))
agent <- rd %>% filter(!(pt %in% FLOOR_PTS))
floor <- rd %>% filter(pt %in% FLOOR_PTS)
cell_real <- agent %>% group_by(zone,clean) %>% summarise(real_n=n(), real_pos=sum(pos), .groups="drop")
ncell <- setNames(cell_real$real_n, paste(cell_real$zone, cell_real$clean))
getn <- function(z,c) { v<-ncell[[paste(z,c)]]; if(is.null(v)) 0 else v }
mprev <- function(z,c) as.numeric(d[[sprintf("val-prev %d %d", z, c)]]) / 100
mfloor <- function(c) as.numeric(d[[sprintf("val-floor-prev 3 %d", c)]]) / 100

rows_cell <- list()
for (z in 1:3) for (c in 0:1){
  rr <- cell_real %>% filter(zone==z, clean==c); if (!nrow(rr)) next
  q <- qsum(mprev(z,c)); w <- wilson(rr$real_pos, rr$real_n); st <- stat_test(rr$real_pos, rr$real_n, 100*q["mean"])
  rows_cell[[paste(z,c)]] <- tibble(stratum=sprintf("Z%d %s", z, ifelse(c==0,"pre","post")),
    model_mean=q["mean"],model_median=q["median"],model_p5=q["p5"],model_p95=q["p95"],model_p99=q["p99"],model_max=q["max"],
    real_n_tested=rr$real_n, real_n_positive=rr$real_pos, real_probability=rr$real_pos/rr$real_n,
    real_5CI=unname(w["lo"]), real_95CI=unname(w["hi"]), test=st["test"], p_value=as.numeric(st["p"]))
}
for (c in 0:1){
  fr <- floor %>% filter(clean==c); if(!nrow(fr)) next
  n<-nrow(fr); p<-sum(fr$pos); q<-qsum(mfloor(c)); w<-wilson(p,n); st<-stat_test(p,n,100*q["mean"])
  rows_cell[[paste("floor",c)]] <- tibble(stratum=sprintf("Z3-FLOOR %s", ifelse(c==0,"pre","post")),
    model_mean=q["mean"],model_median=q["median"],model_p5=q["p5"],model_p95=q["p95"],model_p99=q["p99"],model_max=q["max"],
    real_n_tested=n, real_n_positive=p, real_probability=p/n,
    real_5CI=unname(w["lo"]), real_95CI=unname(w["hi"]), test=st["test"], p_value=as.numeric(st["p"]))
}
cells <- bind_rows(rows_cell)

floor_n <- setNames(sapply(0:1, function(c) nrow(floor %>% filter(clean==c))), c("0","1"))
comp_n    <- function(comp) if (comp$type=="zone") getn(3,comp$c) else unname(floor_n[[as.character(comp$c)]])
comp_prev <- function(comp) if (comp$type=="zone") mprev(3,comp$c) else mfloor(comp$c)
comp_real <- function(comp) {
  if (comp$type=="zone") { rr<-cell_real %>% filter(zone==3,clean==comp$c); c(n=if(nrow(rr))rr$real_n else 0, pos=if(nrow(rr))rr$real_pos else 0) }
  else { fr<-floor %>% filter(clean==comp$c); c(n=nrow(fr), pos=sum(fr$pos)) }
}
margins <- list()
add_combo <- function(label, comps){
  ns <- sapply(comps, comp_n); real <- Reduce(`+`, lapply(comps, comp_real))
  rpos <- unname(real["pos"]); rn <- unname(real["n"])
  runvec <- Reduce(`+`, Map(function(comp,n) comp_prev(comp)*n, comps, ns)) / sum(ns)
  q <- qsum(runvec); w <- wilson(rpos, rn); st <- stat_test(rpos, rn, 100*q["mean"])
  margins[[label]] <<- tibble(stratum=label,
    model_mean=q["mean"],model_median=q["median"],model_p5=q["p5"],model_p95=q["p95"],model_p99=q["p99"],model_max=q["max"],
    real_n_tested=rn, real_n_positive=rpos, real_probability=rpos/rn,
    real_5CI=unname(w["lo"]), real_95CI=unname(w["hi"]), test=st["test"], p_value=as.numeric(st["p"]))
}
add_combo("Zone 3+floor pre",       list(list(type="zone",c=0), list(type="floor",c=0)))
add_combo("Zone 3+floor post",      list(list(type="zone",c=1), list(type="floor",c=1)))
add_combo("Zone 3+floor (pre+post)",list(list(type="zone",c=0), list(type="zone",c=1),
                                          list(type="floor",c=0), list(type="floor",c=1)))
marg <- bind_rows(margins)

finish <- function(tab, bonf){
  tab %>% mutate(overlap=(real_5CI<=100*model_p95)&(real_95CI>=100*model_p5),
    not_sig=is.na(p_value)|p_value>=bonf,
    verdict=ifelse(overlap&not_sig,"COMPATIBLE",ifelse(overlap|not_sig,"PARTIAL","DIVERGE")),
    across(c(model_mean,model_median,model_p5,model_p95,model_p99,model_max,real_probability,real_5CI,real_95CI),~round(.x,3)),
    p_value=signif(p_value,3))
}
bonf_c <- 0.05/nrow(cells); bonf_m <- 0.05/nrow(marg)
cells <- finish(cells, bonf_c); marg <- finish(marg, bonf_m)
zone_tab <- bind_rows(cells, marg)

cat("\n===== SUPPLEMENTARY TABLE - BY ZONE x CLEANING (+ floor) =====\n")
print(as.data.frame(zone_tab %>% select(stratum,real_n_tested,real_n_positive,real_probability,real_5CI,real_95CI,
  model_mean,model_p5,model_p95,overlap,test,p_value,verdict)), row.names=FALSE)
cat(sprintf("COMPATIBLE %d/%d\n", sum(zone_tab$verdict=="COMPATIBLE"), nrow(zone_tab)))
write.csv(zone_tab, file.path(OUT_R,"table_supp_validation_by_zone.csv"), row.names=FALSE)

pd <- zone_tab %>% mutate(stratum=factor(stratum, levels=rev(stratum)))
p <- ggplot(pd, aes(y=stratum)) +
  geom_linerange(aes(xmin=100*model_p5,xmax=100*model_p95), linewidth=5, alpha=.35, colour="#2c7fb8") +
  geom_point(aes(x=100*model_median), colour="#2c7fb8", size=2.5) +
  geom_errorbar(aes(xmin=real_5CI,xmax=real_95CI), width=.3, colour="#d95f02", linewidth=.7, orientation="y") +
  geom_point(aes(x=100*real_probability), colour="#d95f02", size=2.5, shape=17) +
  labs(title="Supplementary table - validation by zone and cleaning state (1000 iterations)",
       subtitle="observed (orange, 95% Wilson CI) vs model (blue, p5-p95)",
       x="Probability of contamination (%)", y=NULL) + theme_bw(base_size=11)
ggsave(file.path(OUT_F,"fig_supp_zone.png"), p, width=9, height=7, dpi=120)

# =============================================================================
# FIGURA DE VIOLINES - prevalencia del modelo frente a la observada por zona
#   (a) zonas 1, 2 y 3 (antes + despues juntos)   (b) zonas 1, 2 y 3, antes y despues de la limpieza
#   (c) prevalencia global de toda la planta (todos los puntos muestreados, antes + despues juntos)
# Violines = distribucion de la prevalencia del modelo en las 1000 iteraciones; punto rojo y bigotes =
# prevalencia observada y su IC 95 % de Wilson. Los estratos combinados ponderan cada iteracion por el n real
# de cada componente, como en add_combo(). Mismo test Chi2/Fisher que las tablas, con Bonferroni dentro de
# cada panel (validacion = sin diferencia significativa).
# =============================================================================
VIOLIN_Z3_FLOOR <- TRUE   # la zona 3 incluye los puntos de muestreo del suelo (como se muestreo en la planta)

vcomp_n    <- function(cp) if (cp$type=="zone") getn(cp$z,cp$c) else unname(floor_n[[as.character(cp$c)]])
vcomp_prev <- function(cp) if (cp$type=="zone") mprev(cp$z,cp$c) else mfloor(cp$c)
vcomp_real <- function(cp) {
  if (cp$type=="zone") { rr<-cell_real %>% filter(zone==cp$z,clean==cp$c); c(n=if(nrow(rr))rr$real_n else 0, pos=if(nrow(rr))rr$real_pos else 0) }
  else { fr<-floor %>% filter(clean==cp$c); c(n=nrow(fr), pos=sum(fr$pos)) }
}
zone_comps <- function(z, cs){
  out <- lapply(cs, function(c) list(type="zone", z=z, c=c))
  if (z==3 && VIOLIN_Z3_FLOOR) out <- c(out, lapply(cs, function(c) list(type="floor", c=c)))
  out
}
violin_stratum <- function(panel, zone, clean, comps){
  ns <- sapply(comps, vcomp_n); real <- Reduce(`+`, lapply(comps, vcomp_real))
  rpos <- unname(real["pos"]); rn <- unname(real["n"])
  runvec <- Reduce(`+`, Map(function(cp,n) vcomp_prev(cp)*n, comps, ns)) / sum(ns)
  q <- qsum(runvec); w <- wilson(rpos, rn); st <- stat_test(rpos, rn, 100*q["mean"])
  list(runs=tibble(panel=panel, zone=zone, clean=clean, prev=100*runvec),
       test=tibble(panel=panel, zone=zone, clean=clean,
         model_mean=q["mean"],model_median=q["median"],model_p5=q["p5"],model_p95=q["p95"],model_p99=q["p99"],model_max=q["max"],
         real_n_tested=rn, real_n_positive=rpos, real_probability=rpos/rn,
         real_5CI=unname(w["lo"]), real_95CI=unname(w["hi"]), test=st["test"], p_value=as.numeric(st["p"])))
}
zlab <- function(z) paste("Zone", z)
vs <- c(lapply(1:3, function(z) violin_stratum("a", zlab(z), "Pre+post", zone_comps(z, 0:1))),
        unlist(lapply(1:3, function(z) lapply(0:1, function(c)
          violin_stratum("b", zlab(z), ifelse(c==0,"Pre","Post"), zone_comps(z, c)))), recursive=FALSE),
        # (c) prevalencia global: todos los puntos muestreados de la planta (la misma poblacion que el total observado).
        # No se usa val-prev-overall, que solo agrupa los agentes de equipo y deja fuera el suelo.
        list(violin_stratum("c", "Whole facility", "Pre+post", unlist(lapply(1:3, zone_comps, cs=0:1), recursive=FALSE))))
v_runs <- bind_rows(lapply(vs, `[[`, "runs"))
v_test <- bind_rows(lapply(vs, `[[`, "test"))
v_test <- bind_rows(lapply(split(v_test, v_test$panel), function(t) finish(t, 0.05/nrow(t)) %>% mutate(bonferroni=0.05/nrow(t))))
v_test <- v_test %>% mutate(label=sprintf("%s\n%s (%s)", ifelse(p_value<0.001,"p < 0.001",sprintf("p = %.2f",p_value)),
                                          ifelse(not_sig,"ns","*"), ifelse(test=="Chi2","χ²",test)))

cat("\n===== VIOLIN FIGURE - model vs observed by zone (Bonferroni within panel) =====\n")
print(as.data.frame(v_test %>% select(panel,zone,clean,real_n_tested,real_n_positive,real_probability,real_5CI,real_95CI,
  model_mean,model_p5,model_p95,test,p_value,bonferroni,verdict)), row.names=FALSE)
cat(sprintf("No significant difference: %d/%d strata\n", sum(v_test$not_sig), nrow(v_test)))
write.csv(v_test %>% select(-label), file.path(OUT_R,"table_violin_validation_by_zone.csv"), row.names=FALSE)

v_runs <- v_runs %>% mutate(clean=factor(clean, levels=c("Pre+post","Pre","Post")))
v_test <- v_test %>% mutate(clean=factor(clean, levels=c("Pre+post","Pre","Post")))
# relleno de los violines por zona (tonos claros; el rojo se reserva para los datos observados)
ZONE_FILL <- c("Zone 1"="#9ECAE1", "Zone 2"="#A1D99B", "Zone 3"="#BCBDDC", "Whole facility"="grey80")
violin_panel <- function(pan, x, facet=NULL){
  r <- filter(v_runs, panel==pan); t <- filter(v_test, panel==pan)
  g <- ggplot(r, aes(.data[[x]], prev)) +
    geom_violin(aes(fill=zone), colour="grey40", linewidth=.3, scale="width", width=.8) +
    scale_fill_manual(values=ZONE_FILL, guide="none") +
    geom_boxplot(width=.08, outlier.shape=NA, fill="white", colour="grey30", linewidth=.3) +
    # media predicha (rombo negro); se explica en el pie de figura, no en la imagen
    stat_summary(fun=mean, geom="point", shape=23, size=2, fill="black", colour="black") +
    # prevalencia observada e IC 95 %, desplazados a la derecha de la caja para que se vea la media predicha
    geom_errorbar(data=t, aes(x=.data[[x]], ymin=real_5CI, ymax=real_95CI), inherit.aes=FALSE,
                  width=.12, colour="red", linewidth=.8, position=position_nudge(x=.16)) +
    geom_point(data=t, aes(x=.data[[x]], y=100*real_probability), inherit.aes=FALSE, colour="red", size=2.6,
               position=position_nudge(x=.16)) +
    geom_text(data=t, aes(x=.data[[x]], y=108, label=label), inherit.aes=FALSE, size=2.8, lineheight=.9) +
    scale_y_continuous(limits=c(0,116), breaks=seq(0,100,25), expand=expansion(mult=c(.01,0))) +
    labs(x=NULL, y="Prevalence of *L. monocytogenes* (%)") +
    theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank())
  if (!is.null(facet)) g <- g + facet_wrap(as.formula(paste("~", facet)), nrow=1)
  g
}
pa <- violin_panel("a", "zone") + labs(tag="A")
pb <- violin_panel("b", "clean", facet="zone") + labs(tag="B")
pc <- violin_panel("c", "zone") + labs(tag="C", y=NULL)
fix_ylab <- function(g) if (requireNamespace("ggtext", quietly=TRUE)) g + theme(axis.title.y=ggtext::element_markdown()) else
  g + ylab("Prevalence of L. monocytogenes (%)")
pa <- fix_ylab(pa); pb <- fix_ylab(pb)
pa <- pa + theme(plot.tag=element_text(face="bold")); pb <- pb + theme(plot.tag=element_text(face="bold")); pc <- pc + theme(plot.tag=element_text(face="bold"))
# composicion: (a) zonas y (c) toda la planta arriba, una junto a otra; (b) antes/despues debajo
pv <- patchwork::wrap_plots(patchwork::wrap_plots(pa, pc, widths=c(3,1)), pb, ncol=1)
ggsave(file.path(OUT_F,"fig_violin_validation_by_zone.png"), pv, width=9, height=8.5, dpi=300)

cat(sprintf("\nOK - %s/table3_validation_by_category*.csv, table_supp_validation_by_zone.csv, %s/*.png\n", OUT_R, OUT_F))
