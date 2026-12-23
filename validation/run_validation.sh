#!/usr/bin/env bash
# Validacion: 1000 iteraciones (local-seed 1-1000) de 104 semanas con el modelo de ../model y despues
# los analisis de R. Mismo procedimiento que la ejecucion publicada: bloques de 96 semillas, las semillas
# que fallan se relanzan (hasta 3 rondas) y las tablas de los bloques se unen en results_raw/final_validation.csv.
#
# Uso:     NETLOGO_HEADLESS=/ruta/a/netlogo-headless.sh THREADS=24 ./run_validation.sh
#          ./run_validation.sh --analysis-only     (analisis de R sobre la tabla publicada de results_raw)
# Requiere NetLogo 7.0.0, Python 3 con pandas y R (ver README.md).
set -u
NL="${NETLOGO_HEADLESS:-netlogo-headless.sh}"
THREADS="${THREADS:-$(nproc)}"
BASE="$(cd "$(dirname "$0")" && pwd)"
RAW="$BASE/results_raw"; STATUS="$BASE/RUN_STATUS"; WORK="$BASE/model_inputs"

run_r() {
  [ -f "$RAW/final_validation.csv" ] || gunzip -k "$RAW/final_validation.csv.gz"
  mkdir -p "$BASE/results_analysis/results" "$BASE/results_analysis/figures"
  cd "$BASE/scripts_R" || exit 1
  for s in final_validation final_characterization final_sensitivity final_clustering validation_by_group; do
    echo "[$(date '+%F %T')] R $s"
    Rscript "analyze_$s.R" > "$BASE/results_analysis_$s.log" 2>&1
    echo "R $s rc=$?"
  done
}
if [ "${1:-}" = "--analysis-only" ]; then run_r; exit 0; fi

# Copia de trabajo del modelo y sus entradas (NetLogo lee las entradas de la carpeta del modelo)
rm -rf "$WORK"; mkdir -p "$WORK" "$RAW"
cp "$BASE/../model/inputs/"* "$WORK/"
cp "$BASE/../model/Listeria_FreshCut_ABM.nlogo" "$WORK/model.nlogo"
cp "$BASE/final_validation.xml" "$WORK/"
rm -f "$STATUS" "$RAW"/final_validation_R*.csv "$RAW/final_validation.csv"
seq 1 1000 > "$RAW/missing_seeds.txt"
cd "$WORK" || exit 1

merge() {
python3 - "$RAW" <<'PY'
import sys, io, glob, pandas as pd
raw = sys.argv[1]
pre, head, rows, seen = [], None, [], set()
for f in sorted(glob.glob(f"{raw}/final_validation_R*.csv")):
    L = open(f).read().splitlines()
    h = [i for i, l in enumerate(L) if l.startswith('"[run number]"')]
    if not h or len(L) <= h[0] + 1: continue
    h = h[0]
    if head is None: pre, head = L[:h], L[h]
    assert L[h] == head, f"different header in {f}"
    d = pd.read_csv(io.StringIO("\n".join(L[h:])))
    for line, s in zip(L[h + 1:], d["local-seed"]):
        if s not in seen: seen.add(s); rows.append(line)
if head: open(f"{raw}/final_validation.csv", "w").write("\n".join(pre + [head] + rows) + "\n")
missing = sorted(set(range(1, 1001)) - seen)
open(f"{raw}/missing_seeds.txt", "w").write("".join(f"{m}\n" for m in missing))
print(f"rows={len(rows)} unique_seeds={len(seen)} missing={len(missing)} {missing[:20]}")
sys.exit(1 if missing else 0)
PY
}

for attempt in 1 2 3 4; do
  [ "$attempt" -gt 1 ] && merge && break
  mapfile -t MISS < "$RAW/missing_seeds.txt"
  for ((i = 0; i < ${#MISS[@]}; i += 96)); do
    tag="R${attempt}_$((i / 96 + 1))"
    vals=""; for s in "${MISS[@]:i:96}"; do vals+="<value value=\"$s\"/>"; done
    sed -e "s/\"final_validation\"/\"final_validation_$tag\"/" \
        -e "s#<steppedValueSet variable=\"local-seed\"[^>]*/>#<enumeratedValueSet variable=\"local-seed\">$vals</enumeratedValueSet>#" \
        final_validation.xml > "final_validation_$tag.xml"
    echo "[$(date '+%F %T')] block $tag (${#MISS[@]} pending; from seed ${MISS[i]})"
    "$NL" --model model.nlogo --setup-file "final_validation_$tag.xml" --experiment "final_validation_$tag" \
          --table "$RAW/final_validation_$tag.csv" --threads "$THREADS" > "$RAW/final_validation_$tag.runlog" 2>&1
    echo "[$(date '+%F %T')] end of block $tag exit=$? errors=$(grep -c 'Exception' "$RAW/final_validation_$tag.runlog")"
    gzip -f "$RAW/final_validation_$tag.runlog"
  done
done
merge || { echo "MERGE_FAILED" > "$STATUS"; exit 1; }
run_r
echo "DONE $(date '+%F %T')" > "$STATUS"
