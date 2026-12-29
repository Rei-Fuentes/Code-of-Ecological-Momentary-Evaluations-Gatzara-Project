#!/usr/bin/env bash
# Runs the whole analysis in order, from the raw export to the figures.
#   bash run_all.sh                  everything
#   N_CORES=8 bash run_all.sh        the network bootstrap on 8 cores (same results, faster)
#   SKIP_LONG=1 bash run_all.sh      skip the long steps and reuse their outputs in tables/
# Each script writes its log to logs/. Afterwards, check the results with:
#   python3 verify/verify.py
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tables figures logs

run() {  # run <script>
  local s="scripts/$1"; local log="logs/${1%.*}.log"
  echo "[$(date '+%H:%M:%S')] $1"
  case "$1" in
    *.R)  Rscript "$s" > "$log" 2>&1 ;;
    *.py) python3 "$s" > "$log" 2>&1 ;;
  esac
}

run 01_preprocess.R
run 02_sample_descriptives.py
run 03_baseline_balance.R
run 04_psychometrics.R
run 05_careless_responding.py
run 06_daily_change.R
run 07_session_groups.R

# Research Questions 1 and 2: links between processes and next-day outcomes
run 11_lagged_multilevel.R
run 12_lagged_sensitivity.R
run 13_person_specific.R
run 14_power_simulation.R
run 15_specificity.R

# Research Question 3: networks
run 21_networks.R
[ "${SKIP_LONG:-0}" = 1 ] || run 22_network_bootstrap.R        # several hours on one core
run 23_network_summaries.R
[ "${SKIP_LONG:-0}" = 1 ] || run 24_network_permutation.R      # several hours on one core
run 25_network_trend.R

# Supplement: sudden gains
run 31_sudden_gains.R
run 32_gain_rates.R
[ "${SKIP_LONG:-0}" = 1 ] || run 33_gains_segment_length.R     # about 15 minutes

run 51_figures.R
run 52_figure1_consort.py

Rscript -e 'sessionInfo()' > logs/sessionInfo.txt 2>&1
echo "Done. Outputs in tables/ and figures/, logs in logs/."
