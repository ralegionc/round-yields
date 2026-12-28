#!/usr/bin/env bash
# Poll the six strand 1 kernels; push set 5 when a CPU slot frees; exit when all are done.
export PYTHONPATH=D:/Useful/tools/kaggle-cli KAGGLE_CONFIG_DIR='D:\Useful\.kaggle' KAGGLE_API_TOKEN='D:\Useful\.kaggle\access_token'
U=bluedragonz
K="round-yields-rounding-model-real-fit round-yields-synthetic-check-set-1 round-yields-synthetic-check-set-2 round-yields-synthetic-check-set-3 round-yields-synthetic-check-set-4 round-yields-synthetic-check-set-5"
pushed5=0
while true; do
  done_n=0; running=0; line=""
  for k in $K; do
    s=$(python -m kaggle kernels status "$U/$k" 2>/dev/null | grep -v outdated | grep -oE 'COMPLETE|ERROR|RUNNING|QUEUED|CANCEL[A-Z_]*|not found|404' | head -1)
    [ -z "$s" ] && s=NONE
    line="$line ${k##*-}:$s"
    case $s in COMPLETE|ERROR|CANCEL*) done_n=$((done_n+1));; RUNNING|QUEUED) running=$((running+1));; esac
  done
  echo "$(date +%H:%M)$line"
  if [ $pushed5 -eq 0 ] && [ $running -lt 5 ]; then
    out=$(python -m kaggle kernels push -p "D:/Useful/tools/kaggle-staging/round-yields-synthetic-check-set-5" 2>&1 | grep -v outdated)
    echo "push set 5: $out"
    echo "$out" | grep -q successfully && pushed5=1
  fi
  [ $done_n -ge 6 ] && break
  sleep 300
done
echo ALL_DONE
