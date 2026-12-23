#!/usr/bin/env bash
# Genera los XML de BehaviorSpace del plan de muestreo (brief v3.1) en scenarios/.
# Configuracion fija = la de la validacion v5.2 (final_validation_R1_*.xml): 104 semanas,
# initial-zone-prevalence 0, sin exportaciones legadas.
# Conjuntos de semillas (disjuntos de la validacion, 1-1000):
#   entrenamiento 200001-200300, evaluacion 100001-101000,
#   robustez: 8 perturbaciones x 100001-100300 (semillas de evaluacion: pareado con la base).
# Uso: scripts/make_xml.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/scenarios"
mkdir -p "$OUT"
TRAIN_FIRST=200001; TRAIN_LAST=200300
EVAL_FIRST=100001;  EVAL_LAST=101000
ROB_LAST=100300
PILOT_N=50
ROBUST=(mu-max-rt_P10 mu-max-rt_P90 maintenance-load_P10 maintenance-load_P90 random-load_P10 random-load_P90 p31_P10 p31_P90)

q() { printf '&quot;%s&quot;' "$1"; }   # valor string para enumeratedValueSet

constants() {
  cat <<EOF
  <enumeratedValueSet variable="floor-exogenous-intro?"><value value="false"/></enumeratedValueSet>
  <enumeratedValueSet variable="initial-zone-prevalence"><value value="0"/></enumeratedValueSet>
  <enumeratedValueSet variable="mu-tc"><value value="-0.28"/></enumeratedValueSet>
  <enumeratedValueSet variable="sd-tc"><value value="0.20"/></enumeratedValueSet>
  <enumeratedValueSet variable="time-of-simulation"><value value="104"/></enumeratedValueSet>
  <enumeratedValueSet variable="export-files?"><value value="false"/></enumeratedValueSet>
  <enumeratedValueSet variable="environment-view"><value value="$(q water)"/></enumeratedValueSet>
  <enumeratedValueSet variable="samples-per-event"><value value="30"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-day"><value value="$(q Friday)"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-pre-clean?"><value value="false"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-post-clean?"><value value="false"/></enumeratedValueSet>
EOF
}

# Exportacion. $1 true|false, $2 subcarpeta de data/raw ("" o "tests/"). run_scenario.sh sustituye @MODEL_MD5@.
export_set() {
  cat <<EOF
  <enumeratedValueSet variable="export-states?"><value value="$1"/></enumeratedValueSet>
  <enumeratedValueSet variable="export-episodes?"><value value="$1"/></enumeratedValueSet>
  <enumeratedValueSet variable="states-dir"><value value="$(q "../data/raw/${2:-}states")"/></enumeratedValueSet>
  <enumeratedValueSet variable="episodes-dir"><value value="$(q "../data/raw/${2:-}episodes")"/></enumeratedValueSet>
  <enumeratedValueSet variable="model-hash"><value value="$(q @MODEL_MD5@)"/></enumeratedValueSet>
EOF
}

seeds() { echo "  <steppedValueSet variable=\"local-seed\" first=\"$1\" step=\"1\" last=\"$2\"/>"; }
scen()  { printf '  <enumeratedValueSet variable="robust-scenario">'; for x in "$@"; do printf '<value value="%s"/>' "$(q "$x")"; done; echo '</enumeratedValueSet>'; }

# Metricas que existen tambien en el v5.2 original (R1).
metrics_v52() {
  cat <<'EOF'
  <metric>final-plant-prevalence</metric>
  <metric>total-prev-list</metric>
  <metric>z1-all-prev-list</metric>
  <metric>z2-all-prev-list</metric>
  <metric>z3-all-prev-list</metric>
  <metric>friday-prev-before-clean</metric>
  <metric>friday-prev-after-clean</metric>
  <metric>val-prev 1 0</metric>
  <metric>val-prev 2 0</metric>
  <metric>val-prev 3 0</metric>
  <metric>val-prev 1 1</metric>
  <metric>val-prev 2 1</metric>
  <metric>val-prev 3 1</metric>
  <metric>val-prev-overall</metric>
  <metric>val-floor-prev 3 0</metric>
  <metric>val-floor-prev 3 1</metric>
  <metric>val-cat-pos</metric>
  <metric>cl-time</metric>
  <metric>mu-max-rt</metric>
  <metric>maintenance-load</metric>
  <metric>random-load</metric>
  <metric>p31</metric>
  <metric>p11</metric>
  <metric>p-random-noise</metric>
  <metric>all-cln-reduction</metric>
EOF
}
metrics_conc() { echo '  <metric>all-conc-list</metric>'; }
metrics_new() {
  cat <<'EOF'
  <metric>n-deep-cleans</metric>
  <metric>n-routine-cleans</metric>
  <metric>model-id</metric>
  <metric>model-hash</metric>
  <metric>netlogo-version</metric>
EOF
}

experiment() {  # $1 nombre; el resto llega por stdin
  echo "<experiment name=\"$1\" repetitions=\"1\" runMetricsEveryStep=\"false\">"
  echo "  <setup>setup</setup>"
  echo "  <go>go</go>"
  echo "  <timeLimit steps=\"17640\"/>"   # = final_validation (el modelo se detiene solo en el tick 17472)
  cat
  echo "</experiment>"
}
prod() { metrics_v52; metrics_new; constants; export_set true; }

{
  echo "<experiments>"
  { prod; scen base; seeds $TRAIN_FIRST $((TRAIN_FIRST + PILOT_N - 1)); } | experiment train_export_pilot
  { prod; scen base; seeds $TRAIN_FIRST $TRAIN_LAST; } | experiment train_export
  echo "</experiments>"
} > "$OUT/train_export.xml"

{
  echo "<experiments>"
  { prod; scen base; seeds $EVAL_FIRST $((EVAL_FIRST + PILOT_N - 1)); } | experiment eval_export_pilot
  { prod; scen base; seeds $EVAL_FIRST $EVAL_LAST; } | experiment eval_export
  echo "</experiments>"
} > "$OUT/eval_export.xml"

{
  echo "<experiments>"
  { prod; scen "${ROBUST[@]}"; seeds $EVAL_FIRST $((EVAL_FIRST + PILOT_N - 1)); } | experiment robust_export_pilot
  { prod; scen "${ROBUST[@]}"; seeds $EVAL_FIRST $ROB_LAST; } | experiment robust_export
  # Un experimento por perturbacion: si la JVM aborta, solo se repite esa perturbacion.
  for s in "${ROBUST[@]}"; do
    { prod; scen "$s"; seeds $EVAL_FIRST $((EVAL_FIRST + PILOT_N - 1)); } | experiment "robust_export_pilot_$s"
    { prod; scen "$s"; seeds $EVAL_FIRST $ROB_LAST; } | experiment "robust_export_$s"
  done
  echo "</experiments>"
} > "$OUT/robust_export.xml"

# ---------------------------------------------------------------- produccion de la Etapa 3
# Semillas restantes tras el piloto, en bloques de CHUNK semillas: si una JVM muere solo se
# repite su bloque. Orden de la cola en scripts/run_stage3.sh.
CHUNK=24
chunks() {  # $1 prefijo, $2 primera, $3 ultima, resto: escenario(s)
  local pre=$1 a=$2 z=$3; shift 3
  local s
  for ((s = a; s <= z; s += CHUNK)); do
    local e=$((s + CHUNK - 1)); ((e > z)) && e=$z
    { prod; scen "$@"; seeds $s $e; } | experiment "${pre}_${s}_${e}"
  done
}
{
  echo "<experiments>"
  chunks train $((TRAIN_FIRST + PILOT_N)) $TRAIN_LAST base
  chunks eval $((EVAL_FIRST + PILOT_N)) $EVAL_LAST base
  for s in "${ROBUST[@]}"; do chunks "robust_$s" $((EVAL_FIRST + PILOT_N)) $ROB_LAST "$s"; done
  echo "</experiments>"
} > "$OUT/prod_chunks.xml"

# ---------------------------------------------------------------- tests de regresion R1-R3, RB
# Semillas 1-20 (las de la validacion): permiten contrastar tambien con su salida guardada.
{
  echo "<experiments>"
  { metrics_v52; metrics_conc; constants; seeds 1 20; } | experiment R1_v52_original
  { metrics_v52; metrics_conc; metrics_new; constants; export_set false tests/; scen base; seeds 1 20; } | experiment R1_export_off
  { metrics_v52; metrics_conc; metrics_new; constants; export_set true tests/; scen base; seeds 1 20; } | experiment R2_export_on
  { metrics_v52; metrics_conc; metrics_new; constants; export_set false tests/; scen base
    echo '  <enumeratedValueSet variable="local-seed"><value value="7"/><value value="7"/><value value="8"/></enumeratedValueSet>'; } | experiment R3_seed
  # RB: cada perturbacion fija solo su parametro y no altera los demas sorteos
  { metrics_v52; metrics_new; constants; export_set false tests/; scen base "${ROBUST[@]}"; seeds 1 2; } | experiment RB_scenarios
  echo "</experiments>"
} > "$OUT/tests.xml"

for f in "$OUT"/*.xml; do python3 -c "import sys,xml.dom.minidom as m; m.parse(sys.argv[1])" "$f" && echo "OK $f"; done

# ---------------------------------------------------------------- R4: experimentos existentes con 2 semillas
# Copia los experimentos de la validacion v5.2 y el incrustado en el modelo, cambiando solo el
# nombre (prefijo R4_), las semillas (1-2) y, en el incrustado, mu-tc a un solo valor.
python3 - "$ROOT" <<'PY'
import re, sys, glob, os
root = sys.argv[1]
src = sorted(glob.glob(os.path.join(root, "..", "validation", "final_validation_*.xml")))
blocks = []
for f in src:
    blocks += re.findall(r'<experiment .*?</experiment>', open(f).read(), re.S)
model = open(os.path.join(root, "models", "v5_2_export.nlogo")).read()
blocks += re.findall(r'<experiment .*?</experiment>', model, re.S)
out = []
for b in blocks:
    b = re.sub(r'<experiment name="([^"]+)"', r'<experiment name="R4_\1"', b, count=1)
    b = re.sub(r'<steppedValueSet variable="local-seed"[^>]*/>', '<steppedValueSet variable="local-seed" first="1" step="1" last="2"/>', b)
    b = re.sub(r'<enumeratedValueSet variable="local-seed">.*?</enumeratedValueSet>', '<steppedValueSet variable="local-seed" first="1" step="1" last="2"/>', b, flags=re.S)
    b = re.sub(r'(<enumeratedValueSet variable="mu-tc">).*?(</enumeratedValueSet>)', r'\1<value value="-0.28"/>\2', b, flags=re.S)
    out.append(b)
open(os.path.join(root, "scenarios", "tests_r4.xml"), "w").write("<experiments>\n" + "\n".join(out) + "\n</experiments>\n")
print("R4:", [re.search(r'name="([^"]+)"', b).group(1) for b in out])
PY
