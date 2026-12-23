suppressPackageStartupMessages(library(dplyr))
B <- ".."   # ejecutar desde validation/scripts_R
raw <- readLines(file.path(B,"results_raw/final_validation.csv")); hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
strip <- function(cell) trimws(gsub("\\[|\\]|\"", "", cell))
pn <- function(cell) as.numeric(strsplit(strip(cell),"\\s+")[[1]])
ag <- read.delim(file.path(B,"model_inputs/agents_smartlist.txt"), header=FALSE)
cleanable <- ag$V7 == 1; emp <- trimws(ag$V8) == "employee"
who <- pn(d[["agents-who"]][1]); items <- strsplit(strip(d[["agents-item"]][1]),"\\s+")[[1]]
stopifnot(length(who)==nrow(ag), all(who == 0:(nrow(ag)-1)), all(items == trimws(ag$V8)))
tm <- t(sapply(d[["cl-time"]], pn)); cc <- t(sapply(d[["cl-avgconc"]], pn))
H <- 17472
Y <- data.frame(
  detect_prev = as.numeric(d[['phase-prev "end" 0']]),
  any_time_all = rowMeans(tm)/H,
  time_niche  = rowMeans(tm[, !cleanable, drop=FALSE])/H,
  time_clean  = rowMeans(tm[, cleanable & !emp, drop=FALSE])/H,
  conc_niche  = rowMeans(log10(cc[, !cleanable, drop=FALSE]+1)),
  conc_clean  = rowMeans(log10(cc[, cleanable & !emp, drop=FALSE]+1)))
inputs <- c("mu-max-rt","all-cln-reduction","all-dcln-reduction","raw-conc","raw-tc","raw-prevalence","floor-cln-reduction","p-condensation","p-food-dropped","spread-tc","p-patch-spread","p-water-spread","p-zone4-intro","zone4-load","p-random-noise","random-load","maintenance-load","prob-cleanable-cln","prob-cleanable-dcln","tc11","tc12","tc13","tc14","tc15","tc21","tc22","tc24","tc25","tc31","tc34","tc41","tc42","tc43","tc51","tc52","p11","p12","p13","p14","p21","p22","p23","p24","p31","p32","p33","p34","p41","p42","p43","p44")
X <- as.data.frame(lapply(inputs, function(v) as.numeric(d[[v]]))); names(X) <- inputs
cat(sprintf("agentes: %d no limpiables, %d limpiables (sin empleados), %d empleados\n", sum(!cleanable), sum(cleanable&!emp), sum(emp)))
sel <- c("tc11","tc25","tc12","p22","p31","p21","p11","p13","mu-max-rt")
out <- sapply(names(Y), function(y){ z <- epiR::epi.prcc(data.frame(X, y=Y[[y]]), sided.test=2); g <- if("gamma"%in%names(z)) z$gamma else z$est; setNames(round(as.numeric(g),2), inputs)[sel] })
print(out)
cat("\nmateriales por tipo de agente (1 S,2 P,3 C,5 G):\n"); print(table(material=ag$V11, cleanable=ifelse(cleanable,"limpiable","no limpiable")))
