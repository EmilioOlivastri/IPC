#!/bin/bash
# Replication demo for IPC (ICRA 2024): spoil public 2D pose graphs with random outlier loop
# closures (upstream scripts/generateDataset.py, vertigo), run IPC (build/ipc_tester_2D) and
# g2o robust-kernel baselines (DCS, GM, Huber), report precision / recall / F1, ATE, RPE, time.
# Env: DATASETS="INTEL CSAIL MIT" (also M3500, slow) OUTLIERS="50 100" (% of inliers)
#      RUNS=1 (Monte Carlo runs/seeds) BASELINES="DCS GM Huber" S_FACTOR=10.0 TH=10.64 (values of bash/ipc_experiments_2D.sh; paper text says s=3)
set -u
DATASETS=${DATASETS:-"INTEL CSAIL MIT FR079"}
OUTLIERS=${OUTLIERS:-"50 100"}
RUNS=${RUNS:-1}
BASELINES=${BASELINES:-"DCS GM Huber"}
S_FACTOR=${S_FACTOR:-10.0}
TH=${TH:-10.64}
IPC=/ipc/build/ipc_tester_2D
RB=/ipc/build/robust_baseline
W=${WORK:-/tmp/ipc_demo}; mkdir -p $W
SUMMARY=$W/summary.tsv
printf "dataset\toutl%%\trun\tmethod\tprecision\trecall\tF1\tATE\tRPE\ttime_s\n" > $SUMMARY
f1() { python3 -c "p,r=$1,$2; print('%.3f'%(2*p*r/(p+r) if p+r>0 else 0))"; }
fail=0
echo "[demo] host load: $(cat /proc/loadavg)"
for ds in $DATASETS; do
  clean=/data/2D/$ds/graph.g2o
  GT=/data/2D/$ds/GT.txt   # authors' SE-Sync ground truth
  nloops=$(awk '$1=="EDGE_SE2"{d=$3-$2; if(d<0)d=-d; if(d>1)n++} END{print n}' $clean)
  nposes=$(grep -c '^VERTEX_SE2' $clean)
  echo "[demo] === $ds: $nposes poses, $nloops inlier loop closures ==="
  # sanity check: plain least-squares optimum of the outlier-free graph vs the SE-Sync GT
  $RB $clean none 0 $nloops $W/${ds}_clean.txt 200 | grep kernel= | sed 's/^/[clean] /'
  echo "[clean] $(python3 /ipc/docker/ate.py $GT $W/${ds}_clean.txt)"
  for pct in $OUTLIERS; do
    nout=$(( (nloops * pct + 50) / 100 ))
    for run in $(seq 0 $((RUNS-1))); do
      sp=$W/${ds}_${pct}_${run}.g2o
      python3 /ipc/scripts/generateDataset.py -i $clean -o $sp -n $nout --seed $((run+1)) > /dev/null
      cfg=$W/${ds}_${pct}_${run}.yaml
      cat > $cfg <<YAML
name : "$ds"
dataset : "$sp"
ground_truth : "$GT"
output : "$W/${ds}_${pct}_${run}_IPC.TRJ"
visualize : 0
canonic_inliers : $nloops
s_factor : $S_FACTOR
k_buddies : 2
use_best_k_buddies : false
use_recovery : true
fast_reject_th : $TH
fast_reject_iter_base : 50
slow_reject_th : $TH
slow_reject_iter_base : 100
YAML
      echo "[demo] $ds outliers=${pct}% ($nout) run=$run : IPC"
      t0=$(date +%s.%N)
      $IPC -c $cfg > $W/${ds}_${pct}_${run}_IPC.log 2>&1 || { echo "[demo] IPC crashed"; tail -5 $W/${ds}_${pct}_${run}_IPC.log; fail=1; continue; }
      t1=$(date +%s.%N)
      grep -E "Size of MAX|Avg Time|Precision|Recall" $W/${ds}_${pct}_${run}_IPC.log | sed 's/^/   /'
      P=$(awk '/^Precision/{print $3}' $W/${ds}_${pct}_${run}_IPC.log); R=$(awk '/^Recall/{print $3}' $W/${ds}_${pct}_${run}_IPC.log)
      read ATE RPE <<< $(python3 /ipc/docker/ate.py $GT $W/${ds}_${pct}_${run}_IPC.TRJ | sed 's/ATE=//;s/RPE=//')
      printf "%s\t%s\t%s\tIPC\t%.3f\t%.3f\t%s\t%s\t%s\t%.2f\n" $ds $pct $run $P $R $(f1 $P $R) $ATE $RPE $(echo "$t1 - $t0" | bc) >> $SUMMARY
      for k in $BASELINES; do
        out=$($RB $sp $k 1.0 $nloops $W/${ds}_${pct}_${run}_$k.txt 100)
        echo "$out" | grep mismatches | sed 's/^/   /'
        line=$(echo "$out" | grep kernel=)
        P=$(echo $line | sed 's/.*precision=\([^ ]*\).*/\1/'); R=$(echo $line | sed 's/.*recall=\([^ ]*\).*/\1/'); T=$(echo $line | sed 's/.*time_s=\([^ ]*\).*/\1/')
        read ATE RPE <<< $(python3 /ipc/docker/ate.py $GT $W/${ds}_${pct}_${run}_$k.txt | sed 's/ATE=//;s/RPE=//')
        printf "%s\t%s\t%s\t%s\t%.3f\t%.3f\t%s\t%s\t%s\t%.2f\n" $ds $pct $run $k $P $R $(f1 $P $R) $ATE $RPE $T >> $SUMMARY
      done
    done
  done
done
echo "[demo] host load: $(cat /proc/loadavg)"
echo "[demo] ===== summary ====="
column -t -s $'\t' $SUMMARY
python3 - $SUMMARY <<'PY'
import sys, csv, collections
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
agg = collections.defaultdict(list)
for r in rows: agg[r['method']].append(r)
print("[demo] mean over all cases:")
for m, rs in agg.items():
    mean = lambda k: sum(float(r[k]) for r in rs) / len(rs)
    print(f"[demo]   {m:7s} P={mean('precision'):.3f} R={mean('recall'):.3f} F1={mean('F1'):.3f} ATE={mean('ATE'):.3f} RPE={mean('RPE'):.4f} time={mean('time_s'):.2f}s  (n={len(rs)})")
ipc = agg.get('IPC', [])
ok = len(ipc) > 0 and sum(float(r['F1']) for r in ipc) / len(ipc) >= 0.8
open('/tmp/ipc_demo_ok', 'w').write('1' if ok else '0')
PY
if [ $fail = 0 ] && [ "$(cat /tmp/ipc_demo_ok)" = 1 ]; then echo "[demo] RESULT: PASS (IPC mean F1 >= 0.8)"; else echo "[demo] RESULT: FAIL"; exit 1; fi
