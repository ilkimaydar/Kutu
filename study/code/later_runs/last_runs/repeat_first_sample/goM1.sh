#!/bin/bash
# goM1.sh "PARTS" STOP_MINUTES : PLAN_M.md, first sample of GBIF requests. Compile and test, records of the paper, control with the old marks, new marks, then the parts S1a (codes, rules, curve, floors), S2y (packing order; rows of BOX-S6), R1a (indexes without codes, published ones), R5a (rules in every order).
# The clock starts here; nothing new begins after STOP_MINUTES. Every finished step is kept (state/); started again on the same machine, the script goes on where it stopped. On a fresh machine: put the returned out/ into this folder and name the missing parts only.
export JOB_T0=$(date +%s) PYTHONDONTWRITEBYTECODE=1; PARTS=${1:-S1a S2y R1a R5a}; STOP=${2:-150}; T=$(nproc); RC=0; lscpu | grep -E "Model name|^CPU\(s\)|L2|L3"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; sha256sum *.hpp *.cpp kit/* r/*.hpp r/*.cpp r/kit/* *.py *.md *.sh *.json *.gz
F="${OPT:--O3} -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; mkdir -p out state; date -u +"start %H:%M:%SZ"
[ -f state/compiled ] || ( for f in registry trees zonemap scan grid2l hint; do g++ $F -DNO_BOOST -c -o kit_$f.o kit/$f.cpp & ( cd r; g++ $F -DNO_BOOST -c -o kit_$f.o kit/$f.cpp ) & done; g++ $F -o bbtest bbtest.cpp & g++ $F -DWITH_KIT -c -o bbcli.o bbcli.cpp & ( cd r; g++ $F -DWITH_KIT -c -o bbcli.o bbcli.cpp ) & wait; g++ $F -o bbcli bbcli.o kit_*.o && g++ $F -o bbcli_r r/bbcli.o r/kit_*.o && ./bbtest ${ROUNDS:-6} && touch state/compiled ) > compile.log 2>&1 & C=$!
if [ ! -f state/marks ]; then [ -d data ] && mv data data_unfinished_$JOB_T0; mkdir -p data; echo "== prep gbif $(date -u +%H:%M:%SZ)"; ${PREP:-python3 prep.py} gbif data || { echo "PART FAILED: prep"; exit 1; }; fi
wait $C; tail -5 compile.log; [ -f state/compiled ] || { cat compile.log; echo "compile or test failed"; exit 1; }
if [ ! -f state/marks ]; then echo "== control and marks $(date -u +%H:%M:%SZ)"; python3 control.py data out; python3 marks.py data/gbif8 e35adf196c430f3cb4e0b7193e48d16c8857c8f13643e2e93afee7f5dc3e4af1 || { echo "PART FAILED: marks"; exit 1; }; cp data/gbif8.json out/gbif8_marks.json; python3 -c "import json;p='out/gbif8_marks.json';F=json.load(open(p));json.dump({k:v for k,v in F.items() if not isinstance(v,list) or k=='dims'},open(p,'w'))"; touch state/marks; fi
part() { echo "== part $1 $(date -u +%H:%M:%SZ)"; if [ ! -d data_$1 ]; then mkdir -p new_$1; for e in box tr te json; do rm -f new_$1/gbif8.$e; done; ln data/gbif8.box new_$1/gbif8.box; cp data/gbif8.tr data/gbif8.te data/gbif8.json new_$1/; mv new_$1 data_$1; fi; BOX_STATE=state/$1.pkl python3 $2 $3 data_$1 out/$1 "$4" --threads $T --stop $STOP || RC=1; }
for p in $PARTS; do case $p in
S1a) part S1a runs.py ./bbcli "${S1A:-thin:gbif8:3,main:gbif8,parts:gbif8,years:gbif8,older:gbif8,curve:gbif8,floors:gbif8}";;
S2y) python3 hand.py && part S2y runs.py ./bbcli "thin:gbif8:3,again:gbif8,s6:gbif8";;
R1a) python3 hand.py && part R1a runr.py ./bbcli_r "stream:gbif8,main:gbif8,own:gbif8,curve:gbif8,split:gbif8";;
R5a) part R5a runs.py ./bbcli "thin:gbif8:3,codes:gbif8,orders:gbif8";; esac; done
cp compile.log out/; ls -la out/*; date -u +"end %H:%M:%SZ"; exit $RC
