#!/bin/bash
# goS6.sh STOP_MINUTES : compile both programs, test, prepare the records of the paper and the same records with other marks for a missing value, count our codes and the other rules (runs4.py), then the indexes without codes and the published ones with the memory of our index (runs5.py)
export JOB_T0=$(date +%s) PYTHONDONTWRITEBYTECODE=1; T=$(nproc); lscpu | grep -E "Model name|^CPU\(s\)"; free -g | sed -n 2p; df -h . | tail -1; g++ --version | head -1; sha256sum *.hpp *.cpp r/*.hpp r/*.cpp r/kit/* *.py *.md *.sh *.json *.gz
F="${OPT:--O3} -march=native -std=c++17 -fopenmp -pthread -Wno-misleading-indentation"; mkdir -p data out; date -u +"start %H:%M:%SZ"
[ -f compiled ] || ( cd r; for f in registry trees zonemap scan grid2l hint; do g++ $F -DNO_BOOST -c -o kit_$f.o kit/$f.cpp & done; g++ $F -DWITH_KIT -c -o bbcli.o bbcli.cpp & cd ..; g++ $F -o bbtest bbtest.cpp & g++ $F -o bbcli bbcli.cpp & wait; g++ $F -o bbcli_r r/bbcli.o r/kit_*.o && ./bbtest ${ROUNDS:-6} && [ -x bbcli ] && touch compiled ) > compile.log 2>&1 & C=$!
echo "== prep $(date -u +%H:%M:%SZ)"; ${PREP:-python3 prep.py} gbif data || echo "PART FAILED: prep"
wait $C; tail -5 compile.log; [ -f compiled ] || { cat compile.log; echo "compile or test failed"; exit 1; }
echo "== count, codes $(date -u +%H:%M:%SZ)"; python3 runs4.py data out --threads $T --stop $1; RC=$?; [ $RC = 0 ] || exit $RC; mv out/result.json out/ours.json; mv out/per_query.npz out/ours.npz
python3 - <<'P'
import json
r, k = json.load(open("out/ours.json")), json.load(open("data/gbifW.json")); own = .195; m = {x["method"].split(":")[2]: x["mem_bytes_per_box"] for x in r["rows"] if x["method"].startswith("P:auto")}
json.dump({"gbifW": dict(L=92.42, S4=23, S2=46, bare={s: dict(tree=f"R:packed:64:{v - own:.3f}", zone="") for s, v in m.items()}, memory=m, sha256=k["sha256"], sha256_test=k["sha256_test"], n=k["n"], d=k["d"], test=983)}, open("from_ours.json", "w")); print("memory of our index by price:", m)
P
echo "== count, rivals $(date -u +%H:%M:%SZ)"; python3 runs5.py ./bbcli_r data out "stream:gbifW,main:gbifW" --threads $T --stop $1; RC=$?; mv out/result.json out/rivals.json; mv out/per_query.npz out/rivals.npz; cp out/ours.json out/result.json; cp compile.log out/; date -u +"end %H:%M:%SZ"; exit $RC
