#!/bin/bash
# The evaluation programs of the first runs once more, with the rivals of the later runs in place of the older ones; then the tables of the later runs themselves.
# usage: bash evaluate.sh OUT_FOLDER      (a few minutes; needs numpy)
set -e; H=$(cd "$(dirname "$0")" && pwd); S=$(cd "$H/../.." && pwd); mkdir -p "$1/csv"; O=$(cd "$1" && pwd); M=$O/merged; C=$O/csv
NEW="$S/results/R1a $S/results/R1b"; COLD="$S/results/R2x"; ORDERS="$S/results/R5a $S/results/R5b $S/results/R5c"
python3 -B "$H/merge_r1.py" "$M" $NEW
python3 -B "$H/merge_r2.py" "$M" "$COLD"
if [ -d "$S/results/S2y" ]; then python3 -B "$H/merge_s2.py" "$M" "$S/results/S2y"; fi      # our own codes, counted again with the engine that builds the same index in every run
python3 -B "$H/fastboot.py" "$H/eval_short_r.py" "$C" "$M/S1a" "$M/S1b" "$M/S2" "$M/S3" "$S/results/BOX-02b"      # eval_short.py with one more row for the cold disk
python3 -B "$H/fastboot.py" "$S/code/rules_short.py" "$O/rules" "$M/S1a" "$M/S1b" "$M/S2" "$M/S3" && cp "$O/rules/rules.csv" "$C/"      # the table of all rules
cp "$S/results/csv_later/fixed.csv" "$C/"                                  # eval_r5.py checks and notes two ratios in this table; extra_short.py below writes it anew
python3 -B "$H/fastboot.py" "$H/eval_r5.py" "$C" "$M" $ORDERS             # every rival in its best order at every size of the memory
python3 -B "$H/keys_short_r.py" "$C"
mkdir -p "$M/W1"; cp -r "$S/results/W1" "$M/W1/out"
python3 -B "$H/fastboot.py" "$S/code/extra_short.py" "$C" "$M"
python3 -B "$H/fastboot.py" "$H/eval_r1.py" "$C" $NEW $COLD
