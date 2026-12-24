#!/bin/bash
# goR2.sh : as goS2.sh of BOX-S2, with run_r2.py: cold disk, 50 million GBIF boxes; then the vessels if at most 17 minutes have passed. The clock starts here; the machine must be alone, times are measured
export JOB_T0=$(date +%s) PYTHONDONTWRITEBYTECODE=1; T=$(nproc); lscpu | grep -E "Model name|^CPU\(s\)|L2|L3"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; uptime; sha256sum *.hpp *.cpp *.py *.md *.sh *.json *.gz
F="${OPT:--O3} -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; mkdir -p data out disk; FIL=$(python3 -c "import os;print(round(1.54*os.sysconf('SC_PAGE_SIZE')*os.sysconf('SC_PHYS_PAGES')/2**30,1))"); [ "$BOX_SMALL" = 1 ] && FIL=0.05
[ -f compiled ] || ( g++ $F -o bbtest bbtest.cpp & g++ $F -o bbcli bbcli.cpp; wait; ./bbtest ${ROUNDS:-4} && touch compiled ) > compile.log 2>&1 & C=$!
echo "== prep $(date -u +%H:%M:%SZ)"; python3 prep100.py data gbif50 ${BIG:-5e7} ${WORKERS:-7} | grep -v -E "https://|bytes, sha256|\.parquet:" ; wait $C; tail -5 compile.log; [ -f compiled ] || { cat compile.log; exit 1; }
echo "== cold gbif50 $(date -u +%H:%M:%SZ), free disk $(df -h . | awk 'NR==2{print $4}')"; python3 run_r2.py ./bbcli data out/gbif50 disk gbif50 --size ${SIZE:-105.95} --filler $FIL --threads $T; RC=$?
E=$(( $(date +%s) - JOB_T0 )); echo "== $E seconds passed"
if [ $E -lt ${VESSELS_UNTIL:-1020} ]; then python3 prep.py ais data | cut -c1-300; python3 run_r2.py ./bbcli data out/ais9 disk ais9 --size ${SIZE2:-146.21} --filler $FIL --threads $T --cold_s 20 || echo "vessels not finished"; else echo "vessels left out, no time"; fi
cp compile.log out/; ls -la disk; date -u +"end %H:%M:%SZ"; exit $RC
