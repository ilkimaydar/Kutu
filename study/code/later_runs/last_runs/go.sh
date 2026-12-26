#!/bin/bash
# go.sh RUN [FOLDER] : lays the files of one of the last runs over a copy of the programs in study/code and starts it there.
# RUN: second_sample, second_sample_b, known_values, known_rivals, whole_marks, repeat_first_sample, repeat_second_sample, repeat_cold_disk. With DRY=1 it only fills the folder.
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
case $1 in                                                                # the species records again, with whole numbers as marks for a missing value
  repeat_first_sample) cp -r "$C/kit" "$W/"; cp "$C/box_probe2.py" "$C/prep.py" "$C/marks.py" "$H/second_sample/control.json" "$W/" ;;
  repeat_second_sample) for f in control.json prep.py second.py requests.json.xz; do cp "$H/second_sample/$f" "$W/"; done; cp "$C/marks.py" "$H/repeat_first_sample/resume.py" "$W/" ;;
  repeat_cold_disk) rm -r "$W/r"; cp "$L/bbcli.cpp" "$W/bbcli_r2.cpp"; rm "$W/bbcli.cpp"; cp "$C/bbcli.cpp" "$W/bbcli_s2.cpp"
    for f in boxbits.hpp cold_requests.json engine_files.py prep100.py run_s2.py marks.py later_runs/run_r2.py; do cp "$C/$f" "$W/"; done ;;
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
  repeat_first_sample) bash goM1.sh ;;
  repeat_second_sample) bash goM2.sh ;;
  repeat_cold_disk) bash goM3.sh ;;                                       # the machine must be alone, times are measured
esac
