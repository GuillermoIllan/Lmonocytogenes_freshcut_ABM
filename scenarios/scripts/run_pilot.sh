#!/usr/bin/env bash
# Piloto de la Etapa 2: 50 semillas de entrenamiento, 50 de evaluacion y 8 perturbaciones x 50.
# Tanda 1: entrenamiento y evaluacion (12 + 12 hilos). Tanda 2: las 8 perturbaciones, 8 JVM x 3 hilos.
# Cada experimento que termine con exit != 0 (p. ej. SIGSEGV de la JVM) se reintenta hasta 2 veces.
# Estado en data/raw/pilot/RUN_STATUS ("PILOT_DONE" al terminar).
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
MODEL=models/v5_2_export.nlogo
ST=data/raw/pilot/RUN_STATUS   # tablas y manifiestos en data/raw/, estados en data/raw/states (reutilizables en produccion)
mkdir -p data/raw/pilot

run_retry() {  # $1 xml, $2 experimento, $3 hilos
  local i
  for i in 1 2 3; do
    scripts/run_scenario.sh "$1" "$2" "$3" "$MODEL" && { echo "OK $2 (intento $i) $(date '+%F %T')" >> "$ST"; return 0; }
    echo "FAIL $2 (intento $i) $(date '+%F %T')" >> "$ST"
    mv "data/raw/$2.manifest" "data/raw/pilot/$2.manifest.fail$i" 2>/dev/null
    mv "data/raw/$2.runlog.gz" "data/raw/pilot/$2.runlog.fail$i.gz" 2>/dev/null
    rm -f models/core.*; mv models/hs_err_pid*.log data/raw/pilot/ 2>/dev/null
  done
  return 1
}

echo "start $(date '+%F %T')" > "$ST"
run_retry scenarios/train_export.xml train_export_pilot 12 &
run_retry scenarios/eval_export.xml eval_export_pilot 12 &
wait
echo "TANDA1_DONE $(date '+%F %T')" >> "$ST"
for s in mu-max-rt_P10 mu-max-rt_P90 maintenance-load_P10 maintenance-load_P90 random-load_P10 random-load_P90 p31_P10 p31_P90; do
  run_retry scenarios/robust_export.xml "robust_export_pilot_$s" 3 &
done
wait
echo "PILOT_DONE $(date '+%F %T')" >> "$ST"
