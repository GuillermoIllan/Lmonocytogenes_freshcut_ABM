#!/usr/bin/env Rscript
# =============================================================================
# ANALISIS DE SENSIBILIDAD POR PRCC (Fig. 3 de Sullivan et al. 2021).
# PRCC (coeficiente de correlacion parcial de rangos) de 51 parametros de entrada (v5.2: +floor-cln-reduction;
# sin floor-conc, floor-to-ss-tc ni floor-to-cb-tc, inactivos con floor-exogenous-intro? = false) frente a la
# prevalencia al final de la jornada (phase-prev "end", 15:00) por zona, la MISMA salida que usa Sullivan
# en su Fig. 3. Bonferroni P < 0.05/k.
# Los PRCC tambien se calculan frente a val-prev (antes/despues de la limpieza), ligada directamente a las
# zonas/celdas de la validacion predictiva real, como tabla suplementaria (calculada antes con N = 200; aqui
# se recalcula sobre las 1000 iteraciones finales por coherencia).
#
# PRCC = correlacion parcial de rangos (identica a epi.prcc si epiR esta disponible; si no, una
# implementacion equivalente en R base, Iman-Conover).
#
# Entrada: ../results_raw/final_validation.csv (1000 iteraciones)
# Salidas: ../results_analysis/results/table_prcc_summary.csv (salida de Sullivan, final de la jornada)
#          ../results_analysis/results/table_prcc_valprev_summary.csv (suplementaria, val-prev)
#          ../results_analysis/figures/fig3_tornado_<zona>.png
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
ad <- tryCatch(dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(FALSE),value=TRUE)))),error=function(e)".")
setwd(ad)
# Rutas relativas a la carpeta de ESTE script (validation/scripts_R).
# Cada una se puede cambiar con una variable de entorno.
BS_CSV   <- Sys.getenv("BS_CSV",   file.path("..","results_raw","final_validation.csv"))
OUT_BASE <- Sys.getenv("FINAL_OUT", file.path("..","results_analysis"))
OUT_R <- file.path(OUT_BASE,"results"); OUT_F <- file.path(OUT_BASE,"figures")
dir.create(OUT_R, showWarnings=FALSE, recursive=TRUE); dir.create(OUT_F, showWarnings=FALSE, recursive=TRUE)
HAVE_EPIR <- requireNamespace("epiR", quietly=TRUE)

prcc_base <- function(X, y){
  k <- ncol(X); n <- nrow(X)
  R <- cbind(apply(X, 2, rank), rank(y)); C <- cor(R)
  B <- tryCatch(solve(C), error=function(e) MASS::ginv(C))
  p <- k + 1; df <- n - k - 2; gamma <- numeric(k); pval <- numeric(k)
  for (i in seq_len(k)){
    g <- -B[i,p]/sqrt(B[i,i]*B[p,p]); gamma[i] <- g
    tval <- g*sqrt(df/(1-g^2)); pval[i] <- 2*pt(-abs(tval), df)
  }
  data.frame(input=colnames(X), PRCC=gamma, p.value=pval, row.names=NULL)
}
prcc_run <- function(X, y){
  if (HAVE_EPIR){
    z <- epiR::epi.prcc(data.frame(X, y), sided.test=2)
    g <- if("gamma"%in%names(z)) z$gamma else z$est
    data.frame(input=colnames(X), PRCC=as.numeric(g), p.value=as.numeric(z$p.value), row.names=NULL)
  } else prcc_base(X, y)
}

raw <- readLines(BS_CSV)
hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
message(sprintf("Model replicates: %d", nrow(d)))

inputs <- c("mu-max-rt","all-cln-reduction","all-dcln-reduction","raw-conc","raw-tc",
            "raw-prevalence","floor-cln-reduction","p-condensation",
            "p-food-dropped","spread-tc","p-patch-spread","p-water-spread","p-zone4-intro",
            "zone4-load","p-random-noise","random-load","maintenance-load",
            "prob-cleanable-cln","prob-cleanable-dcln",
            "tc11","tc12","tc13","tc14","tc15","tc21","tc22","tc24","tc25","tc31","tc34",
            "tc41","tc42","tc43","tc51","tc52",
            "p11","p12","p13","p14","p21","p22","p23","p24","p31","p32","p33","p34",
            "p41","p42","p43","p44")
inputs <- inputs[inputs %in% names(d)]
X0 <- sapply(inputs, function(v) as.numeric(d[[v]]))
sdv <- apply(X0,2,sd,na.rm=TRUE); const <- inputs[is.na(sdv)|sdv==0]
if(length(const)) message("Constant inputs dropped: ", paste(const,collapse=", "))
inputs <- inputs[!inputs%in%const]
X <- as.data.frame(lapply(inputs, function(v) as.numeric(d[[v]]))); names(X) <- inputs
k <- length(inputs); bonf <- 0.05/k
cat(sprintf("\n===== Sullivan-style Fig. 3 | PRCC | %d parameters | Bonferroni=0.05/%d=%.5f =====\n", k, k, bonf))

run_prcc_set <- function(outcomes, tag){
  summ <- list()
  for (on in names(outcomes)){
    y <- as.numeric(d[[outcomes[on]]])
    if (sd(y, na.rm=TRUE)==0){ message("Constant outcome, skipped: ", on); next }
    res <- prcc_run(X,y) %>% mutate(abs=abs(PRCC), sig=p.value<bonf) %>% arrange(desc(abs))
    res$outcome <- on; summ[[on]] <- res
    sg <- res %>% filter(sig)
    cat(sprintf("\n-- [%s] %s -- significant: %s\n", tag, on,
                if(nrow(sg)) paste(sprintf("%s(%.2f)",sg$input,sg$PRCC),collapse=", ") else "none"))
    print(res %>% mutate(PRCC=round(PRCC,3), p.value=signif(p.value,3)) %>% select(input,PRCC,p.value,sig) %>% head(8), row.names=FALSE)

    pr <- if (sum(res$sig)>=2) res %>% filter(sig) else res %>% slice_max(abs, n=8)
    pr <- pr %>% arrange(abs) %>% mutate(input=factor(input, levels=input))
    pT <- ggplot(pr, aes(PRCC, input, fill=sig)) +
      geom_col(colour="grey30", width=.7) +
      geom_vline(xintercept=0) + xlim(-1,1) +
      scale_fill_manual(values=c("TRUE"="grey25","FALSE"="grey80"), guide="none") +
      labs(title=sprintf("Sullivan-style Fig. 3 - PRCC tornado [%s] %s", tag, on),
           subtitle=sprintf("1000 iterations; significant after Bonferroni (P<%.4f) in dark grey", bonf),
           x="PRCC", y=NULL) + theme_bw(base_size=11)
    slug <- gsub("[^a-z0-9]+","_",tolower(paste(tag,on)))
    ggsave(file.path(OUT_F, sprintf("fig3_tornado_%s.png", slug)), pT, width=7.5, height=4.8, dpi=120)
  }
  if (!length(summ)) return(NULL)
  wide <- Reduce(function(a,b) full_join(a,b,by="input"),
    lapply(names(summ), function(on){ s<-summ[[on]]; d2<-s[,c("input","PRCC")]; names(d2)[2]<-on; d2 }))
  wide %>% mutate(across(-input, ~round(.x,3)))
}

# ---- PRINCIPAL: la misma salida que Sullivan (prevalencia al final de la jornada, 15:00) ----
outcomes_eod <- c("Z1"="phase-prev \"end\" 1", "Z2"="phase-prev \"end\" 2",
                   "Z3"="phase-prev \"end\" 3", "Whole facility"="phase-prev \"end\" 0")
outcomes_eod <- outcomes_eod[outcomes_eod %in% names(d)]
wide_eod <- run_prcc_set(outcomes_eod, "end-of-day")
if (!is.null(wide_eod)){
  write.csv(wide_eod, file.path(OUT_R,"table_prcc_summary.csv"), row.names=FALSE)
  cat("\n===== SUMMARY Fig. 3 (parameter x zone, end of day 15:00) =====\n")
  print(as.data.frame(wide_eod), row.names=FALSE)
}

# ---- SUPLEMENTARIO: salida ligada a la validacion predictiva (val-prev antes/despues) ----
outcomes_val <- c("Z1 pre"="val-prev 1 0", "Z1 post"="val-prev 1 1",
                   "Z2 pre"="val-prev 2 0", "Z2 post"="val-prev 2 1",
                   "Z3 pre"="val-prev 3 0", "Z3 post"="val-prev 3 1",
                   "Whole facility"="val-prev-overall")
outcomes_val <- outcomes_val[outcomes_val %in% names(d)]
wide_val <- run_prcc_set(outcomes_val, "val-prev")
if (!is.null(wide_val)){
  write.csv(wide_val, file.path(OUT_R,"table_prcc_valprev_summary.csv"), row.names=FALSE)
}

cat(sprintf("\nOK - %s/table_prcc_summary.csv (+ _valprev_summary.csv), %s/fig3_tornado_*.png\n", OUT_R, OUT_F))
