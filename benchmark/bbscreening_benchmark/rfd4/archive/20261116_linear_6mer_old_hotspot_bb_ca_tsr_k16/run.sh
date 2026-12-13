#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
scripts="$here/../../../scripts"
python=/home/junjiechen/miniforge3/envs/chembio/bin/python
run="$("$python" -c 'from pathlib import Path; import sys,yaml; p=Path(sys.argv[1]).resolve(); print((p.parent / yaml.safe_load(p.read_text())["benchmark"]["output_dir"]).resolve())' "$here/config.yaml")"
final="$here/../../../../../../final/rfdscreening/bbscreening_benchmark/rfd4/20261116-20261117_old/20261116_linear_6mer_old_hotspot_bb_ca_tsr_k16"
"$python" -B -u "$scripts/old_hotspot/run_benchmark.py" --config "$here/config.yaml" "$@"
"$python" -B "$scripts/benchmark_model/geometric_filter.py" "$run" --model rfd4 --workers 4
"$python" -B "$scripts/benchmark_model/export_final.py" --run "$run" --destination "$final"
"$python" -B "$scripts/benchmark_model/export_final.py" --run "$run" --destination "${final}_filtered" --filtered
