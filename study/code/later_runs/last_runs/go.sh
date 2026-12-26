#!/bin/bash
# go.sh RUN [FOLDER] : lays the files of one of the last runs over a copy of the programs in study/code and starts it there.
# RUN: second_sample, second_sample_b, known_values, known_rivals, whole_marks. With DRY=1 it only fills the folder.
set -e
H=$(cd "$(dirname "$0")" && pwd); L=$(cd "$H/.." && pwd); C=$(cd "$L/.." && pwd); W=${2:-work_$1}
[ -d "$H/$1" ] && [ -n "$1" ] || { echo "no run of this name: $1"; exit 2; }
mkdir -p "$W/r/kit"
cp "$C/bbtest.cpp" "$C/box_probe.py" "$C/gbif_queries.json.gz" "$C/loaders.py" "$W/"
cp "$L/same_index/boxbits.hpp" "$L/same_index/bbcli.cpp" "$W/"            # our codes and the other rules
cp "$C/boxbits.hpp" "$L/bbcli.cpp" "$W/r/"; cp "$C/kit/"* "$W/r/kit/"; cp "$L/kit/"* "$W/r/kit/"      # indexes without codes and published indexes
case $1 in
  second_sample_b) cp "$H/second_sample/"* "$W/" ;;
  known_rivals) cp -r "$W/r/." "$W/"; rm -r "$W/r"; cp "$H/known_values/known.py" "$H/known_values/prep.py" "$W/" ;;
esac
case $1 in known_values|whole_marks) cp "$H/second_sample/control.json" "$W/" ;; esac
cp "$H/$1/"* "$H/PLAN_"*.md "$W/"
[ -z "$DRY" ] || exit 0
cd "$W"
case $1 in
  second_sample) bash goS3.sh "control:gbif8,ours:gbifA,rules:gbifA,rivals:gbifA,alone:gbifA,older:gbifA,ours:gbifB,rules:gbifB,rivals:gbifB,whole:gbifA" 70 ;;
  second_sample_b) bash goS3.sh "control:gbif8,whole:gbifA" 40 ;;
  known_values) bash goS4.sh 30 ;;
  known_rivals) bash goS5.sh "stream:gbifK,main:gbifK" 30 ;;
  whole_marks) bash goS6.sh 35 ;;
esac
