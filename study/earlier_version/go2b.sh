#!/bin/bash
# go2b.sh : compile, test, build the data, run. A part that fails does not stop the next one.
T=$(nproc); export PYTHONDONTWRITEBYTECODE=1; lscpu | grep -E "Model name|^CPU\(s\)|L2|L3"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; sha256sum *.hpp *.cpp *.py *.md *.sh
F="-O3 -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; g++ $F -o bbcli bbcli.cpp && g++ $F -o bbtest bbtest.cpp && ./bbtest ${ROUNDS:-24} || exit 1
mkdir -p data out disk; FIL=$(python3 -c "import os;print(round(1.54*os.sysconf('SC_PAGE_SIZE')*os.sysconf('SC_PHYS_PAGES')/2**30,1))"); [ "$BOX_SMALL" = 1 ] && FIL=0.05; BAD=0
step() { echo "== $* ($(date -u +%H:%M:%SZ), free memory $(free -g | awk 'NR==2{print $7}') GB, free disk $(df -h . | awk 'NR==2{print $4}'))"; "$@" || { echo "PART FAILED: $*"; BAD=1; return 1; }; }
step python3 prep.py ais data && step python3 run2b.py ./bbcli data out/ais9 disk --times ais9 --cold ais9 --filler $FIL --threads $T
step python3 prep.py gbif data && step python3 run2b.py ./bbcli data out/gbif8 disk --times gbif8 --threads $T
N=${BIG:-1e8}; { step python3 prep100.py data gbif100 $N ${WORKERS:-7} && step python3 run2b.py ./bbcli data out/gbif100 disk --cold gbif100 --filler $FIL --threads $T; } || { step python3 prep100.py data gbif50 ${HALF:-5e7} 4 && step python3 run2b.py ./bbcli data out/gbif50 disk --cold gbif50 --filler $FIL --threads $T; }
python3 - <<'P'
import json, os
print("SUMMARY")
for x in sorted(os.listdir("out")):
    p = f"out/{x}/result.json"
    if os.path.exists(p):
        for c in json.load(open(p))["criteria"]: print("PASS" if c["passed"] else "FAIL", c["id"], c["what"][:230], c["value"])
P
exit $BAD
