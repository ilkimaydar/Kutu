#!/bin/bash
# evaluate.sh OUT [DONE] : tables of the last runs from their stored rows (needs numpy; two to three minutes). DONE: the folder that ../evaluate.sh has filled, for the tables of the runs on missing values.
set -e
H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../../../results" && pwd); mkdir -p "$1"; O=$(cd "$1" && pwd)
python3 -B "$H/eval_s3.py" "$R/second_sample" "$O/second_eval.csv" > "$O/second_eval.txt"
python3 -B "$H/recount_s3.py" "$R/second_sample" "$O/second_eval.csv"
python3 -B "$H/recount_third.py" "$R/second_sample" "$O/second_eval.csv" "$O/second_recount.json"
python3 -B "$H/make_second.py" "$R/second_sample" "$O"
python3 -B "$H/eval_returning.py" "$O/returning.csv" > "$O/returning.txt"
python3 -B "$H/recount_returning.py" "$O/returning.csv" > "$O/returning_recount.txt"
if [ -n "$2" ]; then
  cp "$R/csv_last/same_blocks.csv" "$R/csv_last/facts_read.json" "$O/"; grep -E "^key|^case\." "$R/csv_last/last.csv" > "$O/case_numbers.csv"
  python3 -B "$H/../fastboot.py" "$H/make_last.py" "$O" "$(cd "$2" && pwd)/merged" > "$O/last.txt"
fi
