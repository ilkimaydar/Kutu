#!/bin/bash
# goS3.sh "STAGES" STOP_MINUTES : compile both programs, test, prepare the records of the paper and both samples of requests, count; the clock starts here and runs3.py starts nothing new after STOP_MINUTES
export JOB_T0=$(date +%s) PYTHONDONTWRITEBYTECODE=1; T=$(nproc); lscpu | grep -E "Model name|^CPU\(s\)|L2|L3"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; sha256sum *.hpp *.cpp r/*.hpp r/*.cpp r/kit/* *.py *.md *.sh *.json *.gz *.xz
F="${OPT:--O3} -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; mkdir -p data out; date -u +"start %H:%M:%SZ"
[ -f compiled ] || ( cd r; for f in registry trees zonemap scan grid2l hint; do g++ $F -DNO_BOOST -c -o kit_$f.o kit/$f.cpp & done; g++ $F -DWITH_KIT -c -o bbcli.o bbcli.cpp & cd ..; g++ $F -o bbtest bbtest.cpp & g++ $F -o bbcli bbcli.cpp & wait; g++ $F -o bbcli_r r/bbcli.o r/kit_*.o && ./bbtest ${ROUNDS:-6} && [ -x bbcli ] && touch compiled ) > compile.log 2>&1 & C=$!
echo "== prep gbif $(date -u +%H:%M:%SZ)"; ${PREP:-python3 prep.py} gbif data || echo "PART FAILED: prep"
wait $C; tail -5 compile.log; [ -f compiled ] || { cat compile.log; echo "compile or test failed"; exit 1; }
echo "== count $(date -u +%H:%M:%SZ)"; python3 runs3.py data out "$1" --threads $T --stop $2; RC=$?; cp compile.log out/; date -u +"end %H:%M:%SZ"; exit $RC
