#!/usr/bin/env bash
# Ejecuta un experimento de BehaviorSpace en NetLogo headless.
# Uso: scripts/run_scenario.sh <xml> <experiment> <threads> <modelo.nlogo>
#   ej.: scripts/run_scenario.sh scenarios/eval_export.xml eval_export 24 models/v5_2_export.nlogo
# Variables opcionales: RAW_SUBDIR (subcarpeta de data/raw para la tabla), OUT_TAG, RUN_TIMEOUT.
# Salidas: data/raw/<experiment>.csv (tabla), data/raw/{states,episodes}/*.csv.gz (si se exportan),
#          data/raw/<experiment>.manifest (version de NetLogo, md5 del modelo y del XML, semillas, tiempos).
set -uo pipefail
NL="${NETLOGO_HEADLESS:-netlogo-headless.sh}"   # NetLogo 7.0.0
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -eq 4 ] || { echo "uso: $0 <xml> <experiment> <threads> <modelo.nlogo>" >&2; exit 2; }
XML="$(realpath "$1")"; EXP="$2"; THREADS="$3"; MODEL="$(realpath "$4")"
RAW="$ROOT/data/raw${RAW_SUBDIR:+/$RAW_SUBDIR}"
mkdir -p "$RAW" "$RAW/states" "$RAW/episodes"
OUT="$EXP${OUT_TAG:+_$OUT_TAG}"   # OUT_TAG (opcional) distingue el mismo experimento en modelos distintos
TABLE="$RAW/$OUT.csv"; LOG="$RAW/$OUT.runlog"; MAN="$RAW/$OUT.manifest"

MD5="$(md5sum "$MODEL" | cut -d' ' -f1)"
TMPXML="$(mktemp --suffix=.xml)"
sed "s/@MODEL_MD5@/$MD5/g" "$XML" > "$TMPXML"
NLVER="$(basename "$(dirname "$NL")")"

{
  echo "experiment: $EXP"
  echo "xml: $XML (md5 $(md5sum "$XML" | cut -d' ' -f1))"
  echo "model: $MODEL (md5 $MD5)"
  echo "netlogo: $NLVER"
  echo "threads: $THREADS"
  echo "host: $(hostname)"
  echo "start: $(date '+%F %T')"
} > "$MAN"

# El modelo lee sus entradas por ruta relativa: se ejecuta desde su directorio.
cd "$(dirname "$MODEL")" || exit 1
T0=$(date +%s)
# timeout: si NetLogo falla al compilar, la JVM puede quedarse colgada.
timeout "${RUN_TIMEOUT:-172800}" "$NL" --model "$(basename "$MODEL")" --setup-file "$TMPXML" \
  --experiment "$EXP" --table "$TABLE" --threads "$THREADS" > "$LOG" 2>&1
RC=$?
T1=$(date +%s)
rm -f "$TMPXML"

# Comprimir los estados y episodios exportados en esta ejecucion (ficheros aun sin comprimir).
# Se saltan los ficheros abiertos por otra JVM en paralelo: los comprime su propio experimento.
find "$RAW/states" "$RAW/episodes" -maxdepth 1 -name '*.csv' -newermt "@$T0" -print0 |
  while IFS= read -r -d '' f; do fuser -s "$f" 2>/dev/null || gzip -f "$f"; done

NRUNS=$(awk '/^"\[run number\]"/{h=1; next} h && NF{n++} END{print n+0}' "$TABLE" 2>/dev/null)
{
  echo "end: $(date '+%F %T')"
  echo "elapsed_s: $((T1 - T0))"
  echo "exit_code: $RC"
  echo "runs_in_table: $NRUNS"
  grep -m3 -i 'exception\|error' "$LOG" | sed 's/^/log: /'
} >> "$MAN"
gzip -f "$LOG"
echo "[$EXP] exit=$RC runs=$NRUNS elapsed=$((T1 - T0))s"
exit $RC
