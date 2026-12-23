# Carga los modulos del pipeline en orden de dependencias. Ejecutar desde scenarios/
# (o definir SAMPLING_ROOT).
for (f in c("universe.R", "detect.R", "metrics_sp.R", "metrics_detection.R", "rankings.R", "plans.R",
            "long_episodes.R", "evaluate.R", "robustness.R", "figures.R")) {
  ff <- file.path(Sys.getenv("SAMPLING_ROOT", "."), "R", f)
  if (file.exists(ff)) source(ff)
}
