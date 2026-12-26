#!/bin/bash
# goS4.sh STOP_MINUTES : compile, test, prepare the records of the paper and the same records without gaps, count
export JOB_T0=$(date +%s) PYTHONDONTWRITEBYTECODE=1; T=$(nproc); lscpu | grep -E "Model name|^CPU\(s\)"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; sha256sum *.hpp *.cpp *.py *.md *.sh *.json *.gz
F="${OPT:--O3} -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; mkdir -p data out; date -u +"start %H:%M:%SZ"
[ -f compiled ] || ( g++ $F -o bbtest bbtest.cpp & g++ $F -o bbcli bbcli.cpp & wait; ./bbtest ${ROUNDS:-6} && [ -x bbcli ] && touch compiled ) > compile.log 2>&1 & C=$!
echo "== prep $(date -u +%H:%M:%SZ)"; ${PREP:-python3 prep.py} gbif data || echo "PART FAILED: prep"
wait $C; tail -5 compile.log; [ -f compiled ] || { cat compile.log; echo "compile or test failed"; exit 1; }
echo "== count $(date -u +%H:%M:%SZ)"; python3 runs4.py data out --threads $T --stop $1; RC=$?; cp compile.log out/; date -u +"end %H:%M:%SZ"; exit $RC
