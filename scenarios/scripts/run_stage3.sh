#!/usr/bin/env bash
# Produccion de la Etapa 3: las 3200 runs restantes (entrenamiento 200051-200300, evaluacion
# 100051-101000, 8 perturbaciones x 100051-100300) en bloques de 24 semillas (scenarios/prod_chunks.xml).
# JOBS JVM en paralelo x THREADS hilos, con el heap acotado (en el piloto, 8 JVM con
# MaxRAMPercentage=50 agotaron la memoria y el kernel mato 3). Cola: entrenamiento, las primeras
# evaluaciones (cribado), robustez y el resto de la evaluacion. Cada bloque fallido se reintenta
# hasta 2 veces; los bloques ya terminados (manifiesto con exit 0) se saltan, asi que el script
# se puede relanzar. Estado en data/raw/stage3/RUN_STATUS ("STAGE3_DONE" al terminar).
# Uso: scripts/run_stage3.sh [JOBS=4] [THREADS=6] [XMX=12g]
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
JOBS=${1:-4}; THREADS=${2:-6}; XMX=${3:-12g}
export MODEL=models/v5_2_export.nlogo XML=scenarios/prod_chunks.xml THREADS
export ST=data/raw/stage3/RUN_STATUS
export JAVA_TOOL_OPTIONS="-Xmx$XMX"   # prevalece sobre -XX:MaxRAMPercentage de netlogo-headless.sh
mkdir -p data/raw/stage3

run_chunk() {  # $1 experimento
  local e=$1 i
  if grep -q '^exit_code: 0$' "data/raw/$e.manifest" 2>/dev/null; then echo "SKIP $e" >> "$ST"; return 0; fi
  for i in 1 2 3; do
    scripts/run_scenario.sh "$XML" "$e" "$THREADS" "$MODEL" > /dev/null && { echo "OK $e (intento $i) $(date '+%F %T')" >> "$ST"; return 0; }
    echo "FAIL $e (intento $i) $(date '+%F %T')" >> "$ST"
    mv "data/raw/$e.manifest" "data/raw/stage3/$e.manifest.fail$i" 2>/dev/null
    mv "data/raw/$e.runlog.gz" "data/raw/stage3/$e.runlog.fail$i.gz" 2>/dev/null
  done
  return 1
}
export -f run_chunk

EXPS=$(grep -o 'experiment name="[^"]*"' "$XML" | cut -d'"' -f2)
{
  grep '^train_' <<< "$EXPS"
  grep '^eval_' <<< "$EXPS" | awk -F_ '$2 <= 100200'
  grep '^robust_' <<< "$EXPS"
  grep '^eval_' <<< "$EXPS" | awk -F_ '$2 > 100200'
} > data/raw/stage3/queue.txt

echo "start $(date '+%F %T') jobs=$JOBS threads=$THREADS xmx=$XMX chunks=$(wc -l < data/raw/stage3/queue.txt)" >> "$ST"
xargs -a data/raw/stage3/queue.txt -P "$JOBS" -I{} bash -c 'run_chunk "$1"' _ {}
# Ficheros que quedaron sin comprimir (ninguno esperado) y comprobacion final.
find data/raw/states data/raw/episodes -maxdepth 1 -name '*.csv' -print0 | xargs -0 -r gzip -f
echo "STAGE3_DONE $(date '+%F %T') states=$(ls data/raw/states | grep -c 'csv.gz$')" >> "$ST"
