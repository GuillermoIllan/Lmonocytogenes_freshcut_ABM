#!/usr/bin/env bash
# Tests de regresion de la Etapa 1 (R1-R4 y RB) en tres tandas de <= 24 hilos.
# Despues: Rscript R/tests/run_stage1_tests.R
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
RUN=scripts/run_scenario.sh
ORIG=../final_validation_291026_v5_2/model_inputs/model.nlogo   # = 01_modelo_v5_2 (mismo md5)
EXPM=models/v5_2_export.nlogo
mkdir -p data/raw/tests
export RAW_SUBDIR=tests
echo "start $(date '+%F %T')" > data/raw/tests/RUN_STATUS
# Tanda 1: R1 en el original y en la copia (exportacion apagada)
$RUN scenarios/tests.xml R1_v52_original 12 "$ORIG" &
$RUN scenarios/tests.xml R1_export_off 12 "$EXPM" &
wait
# Tanda 2: R2 (exportacion encendida), R3 (semillas) y RB (perturbaciones)
$RUN scenarios/tests.xml R2_export_on 10 "$EXPM" &
$RUN scenarios/tests.xml R3_seed 3 "$EXPM" &
$RUN scenarios/tests.xml RB_scenarios 10 "$EXPM" &
wait
# Tanda 3: R4, cada experimento existente con 2 semillas sobre la copia
for e in $(grep -o 'experiment name="R4_[^"]*"' scenarios/tests_r4.xml | cut -d'"' -f2); do
  $RUN scenarios/tests_r4.xml "$e" 2 "$EXPM" &
done
wait
echo "TESTS_DONE $(date '+%F %T')" >> data/raw/tests/RUN_STATUS
