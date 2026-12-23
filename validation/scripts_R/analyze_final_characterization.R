#!/usr/bin/env Rscript
# =============================================================================
# CARACTERIZACION POR SIMULACION (Fig. 2 de Sullivan et al. 2021).
# Diagramas de violin de la prevalencia de Listeria por zona (toda la planta/Z1/Z2/Z3) en 4 fases de la
# jornada: antes de producir (08:00), inicio (09:00), mitad de la produccion (12:00) y final (15:00).
# Dia real de muestreo (viernes), 1000 iteraciones.
# NOTA (alcance acordado): solo el panel zona x fase, sin panel por dia de la semana (Sullivan compara
# lunes/miercoles/viernes como caracterizacion adicional, no central para la validacion; se omite porque
# el valor de la meseta ya es estable entre dias).
#
# Entrada: ../results_raw/final_validation.csv (1000 iteraciones)
# Salidas: ../results_analysis/results/table_characterization.csv,
#          ../results_analysis/figures/fig2_characterization.png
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

raw <- readLines(BS_CSV)
hi <- grep('^"\\[run number\\]"', raw)[1]
d <- read.csv(text=paste(raw[hi:length(raw)],collapse="\n"), check.names=FALSE)
message(sprintf("Model replicates: %d | phase-days (range): %s",
                nrow(d), paste(range(d[["phase-days"]]),collapse="-")))

phases <- c(preop="pre", beginning="beg", mid="mid", end="end")
zones  <- c("Whole facility"=0, "Zone 1"=1, "Zone 2"=2, "Zone 3"=3)
col_pz <- function(ph, z) sprintf('phase-prev "%s" %d', ph, z)

long <- expand.grid(phase=names(phases), zone=names(zones), stringsAsFactors=FALSE) %>%
  rowwise() %>% mutate(col=col_pz(phases[[phase]], zones[[zone]])) %>% ungroup()
char_long <- bind_rows(lapply(seq_len(nrow(long)), function(i){
  v <- as.numeric(d[[long$col[i]]])
  tibble(phase=long$phase[i], zone=long$zone[i], prev=v)
}))
char_long$phase <- factor(char_long$phase, levels=c("preop","beginning","mid","end"))
char_long$zone  <- factor(char_long$zone,  levels=names(zones))

char_tab <- char_long %>% group_by(zone, phase) %>%
  summarise(mean=mean(prev), p5=quantile(prev,.05), p50=median(prev),
            p95=quantile(prev,.95), .groups="drop") %>%
  mutate(across(c(mean,p5,p50,p95), ~round(.x,2)))
write.csv(char_tab, file.path(OUT_R,"table_characterization.csv"), row.names=FALSE)
cat("\n===== Sullivan-style Fig. 2: prevalence (%) by zone x phase of the working day (Friday, plateau) =====\n")
print(as.data.frame(char_tab), row.names=FALSE)

pV <- ggplot(char_long, aes(phase, prev, fill=zone)) +
  geom_violin(scale="width", alpha=.5, colour="grey40", linewidth=.3) +
  geom_boxplot(width=.12, outlier.size=.4, alpha=.8, position=position_dodge(.9)) +
  facet_wrap(~zone, nrow=1) +
  labs(title="Sullivan et al. 2021 Fig. 2 style - Characterisation at plateau (104 weeks, Friday)",
       subtitle="preop (08:00) - beginning (09:00) - mid (12:00) - end (15:00); 1000 iterations",
       x=NULL, y="Detectable prevalence (%)") +
  theme_bw(base_size=11) + theme(legend.position="none", axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(OUT_F,"fig2_characterization.png"), pV, width=11, height=4.5, dpi=120)

cat(sprintf("\nOK - %s/table_characterization.csv, %s/fig2_characterization.png\n", OUT_R, OUT_F))
