#!/usr/bin/env Rscript
# Validacion por GRUPO de categorias (10-nov-2026), sin volver a simular.
# Los grupos son uniones de categorias del modelo (z-item-name) definidas en category_groups.csv.
# Prevalencia del modelo por iteracion = sum(positivas) / sum(muestras) de las categorias del grupo
# (val-cat-n / val-cat-pos), igual que se calcula la observada. El suelo sale del muestreo de parches,
# como en analyze_final_validation.R. Tests, IC de Wilson, solapamiento y Bonferroni: identicos.
suppressPackageStartupMessages({ library(dplyr); library(readxl); library(stringr); library(tibble) })
ad <- tryCatch(dirname(normalizePath(sub("--file=","",grep("--file=",commandArgs(FALSE),value=TRUE)))),error=function(e)".")
BS_CSV <- Sys.getenv("BS_CSV", file.path(ad,"..","results_raw","final_validation.csv"))
REAL   <- Sys.getenv("REAL_XLSX", file.path(ad,"..","data_real","data_real_sampling_cut-fruits.xlsx"))
GROUPS <- Sys.getenv("CAT_GROUPS", file.path(ad,"category_groups.csv"))
OUT_R  <- Sys.getenv("OUT_R", file.path(ad,"..","results_analysis","results"))
dir.create(OUT_R, showWarnings=FALSE, recursive=TRUE)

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

grp_map <- read.csv(GROUPS, stringsAsFactors=FALSE)
to_group <- function(x){ g <- grp_map$group[match(as.character(x), grp_map$category)]
  if (any(is.na(g))) stop("categorias sin grupo: ", paste(unique(x[is.na(g)]), collapse=", ")); g }

raw <- readLines(BS_CSV); hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
parse_num <- function(cell){ c<-str_replace_all(cell,"[\\[\\]\"]",""); suppressWarnings(as.numeric(str_split(str_trim(c),"\\s+")[[1]])) }
parse_str <- function(cell){ c<-str_replace_all(cell,"[\\[\\]\"]",""); str_split(str_trim(c),"\\s+")[[1]] }
cat_names <- parse_str(d[["val-cat-names"]][1]); g_model <- to_group(cat_names)

real_all <- read_excel(REAL) %>% transmute(sampling_number=as.integer(sampling_number),
  clean=as.integer(cleaning_disinfection), group=to_group(as.character(category)), pos=as.integer(lm_detection))
stopifnot(nrow(real_all) == 254)

model_group <- function(ncol, poscol){
  N <- do.call(rbind, lapply(d[[ncol]], parse_num)); P <- do.call(rbind, lapply(d[[poscol]], parse_num))
  out <- lapply(unique(g_model), function(g){ cols <- which(g_model==g)
    n <- rowSums(N[,cols,drop=FALSE]); p <- rowSums(P[,cols,drop=FALSE])
    v <- ifelse(n>0, p/n, NA); v <- v[!is.na(v)]; if(!length(v)) return(NULL)
    q <- qsum(v); tibble(group=g, model_mean=q["mean"], model_median=q["median"], model_p5=q["p5"],
      model_p95=q["p95"], model_p99=q["p99"], model_max=q["max"]) })
  bind_rows(out)
}
floor_row <- function(){
  fr <- filter(real_all, group=="Floor"); n0 <- sum(fr$clean==0); n1 <- sum(fr$clean==1)
  mp <- function(c) as.numeric(d[[sprintf("val-floor-prev 3 %d", c)]]) / 100
  q <- qsum((mp(0)*n0 + mp(1)*n1)/(n0+n1))
  tibble(group="Floor", model_mean=q["mean"], model_median=q["median"], model_p5=q["p5"],
    model_p95=q["p95"], model_p99=q["p99"], model_max=q["max"])
}
streams <- list(list("pooled","val-cat-n","val-cat-pos",NULL), list("M1","val-cat-n-camp 1","val-cat-pos-camp 1",1),
                list("M2","val-cat-n-camp 2","val-cat-pos-camp 2",2), list("M3","val-cat-n-camp 3","val-cat-pos-camp 3",3))
res <- list()
for (s in streams){
  rc <- (if (is.null(s[[4]])) real_all else filter(real_all, sampling_number==s[[4]])) %>%
    group_by(group) %>% summarise(real_n=n(), real_pos=sum(pos), .groups="drop") %>% rowwise() %>%
    mutate(real_prob=real_pos/real_n, real_lo=wilson(real_pos,real_n)["lo"], real_hi=wilson(real_pos,real_n)["hi"]) %>% ungroup()
  mt <- model_group(s[[2]], s[[3]])
  if (s[[1]]=="pooled") mt <- bind_rows(mt, floor_row()) else rc <- filter(rc, group!="Floor")
  comp <- inner_join(rc, mt, by="group"); bonf <- 0.05/nrow(comp)
  comp <- comp %>% mutate(overlap=(real_lo<=100*model_p95)&(real_hi>=100*model_p5))
  tp <- t(sapply(seq_len(nrow(comp)), function(i) stat_test(comp$real_pos[i], comp$real_n[i], 100*comp$model_mean[i])))
  comp$p_value <- as.numeric(tp[,"p"]); comp$test <- tp[,"test"]
  comp <- comp %>% mutate(not_sig=p_value>=bonf,
      verdict=ifelse(overlap&not_sig,"COMPATIBLE",ifelse(overlap|not_sig,"PARTIAL","DIVERGE")),
      across(c(starts_with("model_"),real_prob,real_lo,real_hi),~round(.x,3)), p_value=signif(p_value,3), stream=s[[1]]) %>%
    arrange(desc(real_n)) %>%
    select(stream, group, model_mean, model_median, model_p5, model_p95, model_p99, model_max,
           real_n_tested=real_n, real_n_positive=real_pos, real_probability=real_prob, real_5CI=real_lo, real_95CI=real_hi,
           overlap, test, p_value, verdict)
  cat(sprintf("\n===== BY GROUP [%s] | groups=%d | Bonferroni=%.4f | COMPATIBLE %d | PARTIAL %d | DIVERGE %d =====\n",
    s[[1]], nrow(comp), bonf, sum(comp$verdict=="COMPATIBLE"), sum(comp$verdict=="PARTIAL"), sum(comp$verdict=="DIVERGE")))
  print(as.data.frame(comp), row.names=FALSE)
  res[[s[[1]]]] <- comp
}
write.csv(res$pooled, file.path(OUT_R,"table3_validation_by_group.csv"), row.names=FALSE)
write.csv(bind_rows(res), file.path(OUT_R,"table3_validation_by_group_all.csv"), row.names=FALSE)
cat("\nOK -", file.path(OUT_R,"table3_validation_by_group*.csv"), "\n")
