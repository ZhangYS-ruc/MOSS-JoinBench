#!/bin/bash
# MOSS-OmniJoin reproduction runner (no parameter tuning; uses existing build)
set -u
EXEC=./moss_omnijoin
THREADS=${THREADS:-768}
S_SIZE=${S_SIZE:-1073741824}
RES=./results
mkdir -p "$RES"

NUMA_TAGS=("baseline" "basic-numa" "numa-aware" "bind-0-2" "interleave-0-3" "bind-0-0")
NUMA_WRAPPERS=("" "" "" "numactl --cpunodebind=0 --preferred=2" "numactl --interleave=0-3" "numactl --cpunodebind=0 --preferred=0")
NUMA_ARGS=("" "--basic-numa" "--numa-aware" "" "" "")

TIME=; TPS=; VMPEAK=; RSS=; UTIL=; WALL=; OUT=

extract_metrics() {
  local O="$1" R="$2"
  TIME=$(printf '%s\n' "$O" | grep -m1 "ALGO WRAPPER WALL-CLOCK" | sed 's/.*: *//' | awk '{print $1}')
  if [ -z "${TIME:-}" ]; then
    TIME=$(printf '%s\n' "$O" | grep -m1 "Join Total Compute Time" | sed 's/.*= *//' | awk '{print $1}')
  fi
  VMPEAK=$(printf '%s\n' "$O" | grep -m1 "TOTAL-MEM-USE-MB:" | sed 's/.*: *//' | awk '{print $1}')
  RSS=$(printf '%s\n' "$O" | grep -m1 "MEM-RSS-MB:" | sed 's/.*: *//' | awk '{print $1}')
  UTIL=$(printf '%s\n' "$O" | grep -m1 "MEM-UTILIZATION:" | sed 's/.*: *//' | awk '{print $1}')
  TIME=${TIME:-N/A}; VMPEAK=${VMPEAK:-N/A}; RSS=${RSS:-N/A}; UTIL=${UTIL:-N/A}
  TPS="N/A"
  case "$TIME" in N/A|0.0000|"") ;; *) TPS=$(awk -v s="$S_SIZE" -v t="$TIME" 'BEGIN{printf "%.2f", s/t/1048576}');; esac   # [G10] 探针侧元组/秒/2^20，与 campaign 统一
}

extract_star() {
  local O="$1"
  TOTAL_TIME=$(printf '%s\n' "$O" | grep -m1 "Total Wall-Clock Time" | sed 's/.*: *//' | awk '{print $1}')
  PURE_COMP=$(printf '%s\n' "$O" | grep -m1 "1. Pure Compute Time" | sed 's/.*: *//' | awk '{print $1}')
  MAT_TIME=$(printf '%s\n' "$O" | grep -m1 "2. Materialization Time" | sed 's/.*: *//' | awk '{print $1}')
  WRAP_PREP=$(printf '%s\n' "$O" | grep -m1 "3. Data Wrapper Prep" | sed 's/.*: *//' | awk '{print $1}')
  OS_MEM=$(printf '%s\n' "$O" | grep -m1 -E "(3|4)\. OS Mem Alloc/Free" | sed 's/.*: *//' | awk '{print $1}')
  TOTAL_TIME=${TOTAL_TIME:-N/A}; PURE_COMP=${PURE_COMP:-N/A}; MAT_TIME=${MAT_TIME:-N/A}; WRAP_PREP=${WRAP_PREP:-0}; OS_MEM=${OS_MEM:-N/A}
}

run_it() {
  local A="$1" R="$2" W="$3" G="$4" X="$5" t0 t1
  t0=$(date +%s.%N)
  OUT=$(timeout 1800 $W $EXEC -a "$A" -n "$THREADS" -r "$R" -s "$S_SIZE" $G $X 2>&1)
  t1=$(date +%s.%N)
  WALL=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.4f", b-a}')
  extract_metrics "$OUT" "$R"
}

run_part_thread() {
  local F="$RES/thread_scaling.csv"; local R=8388608
  echo "Algorithm,Threads,R_Size,S_Size,Time_Sec,Throughput_MTps,Wall_Sec" > "$F"
  for ALGO in NPO PRO PRHO VJ-1B PRVJ-1B m-way mpsm m-pass; do
    for T in 1 2 4 8 16 24 32 48 64 96 128 192 256 384 512 768; do
      [ "$ALGO" = "m-pass" ] && [ "$T" = "1" ] && continue
      local t0 t1
      t0=$(date +%s.%N)
      OUT=$(timeout 900 $EXEC -a "$ALGO" -n "$T" -r "$R" -s "$S_SIZE" 2>&1)
      t1=$(date +%s.%N)
      WALL=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.4f", b-a}')
      extract_metrics "$OUT" "$R"
      echo "$ALGO,$T,$R,$S_SIZE,$TIME,$TPS,$WALL" >> "$F"
      echo "[thread] $ALGO T=$T TIME=$TIME WALL=$WALL"
    done
  done
}

run_part_starjoin() {
  local F="$RES/starjoin.csv"
  echo "Algorithm,NUMA_Mode,Chiplet_Aware,Total_Wall_Clock_Sec,Pure_Compute_Sec,Materialization_Sec,Wrapper_Prep_Sec,OS_Mem_Sec,Wall_Sec" > "$F"
  for ALGO in starjoin-npo starjoin-vj starjoin-pro; do
    for i in 0 1 2 3 4 5; do
      local TAG="${NUMA_TAGS[$i]}" WRAP="${NUMA_WRAPPERS[$i]}" ARG="${NUMA_ARGS[$i]}"
      for CA in 0 1; do
        local EXTRA=""; [ "$CA" = "1" ] && EXTRA="--chiplet-aware --cpc=16"
        local t0 t1
        t0=$(date +%s.%N)
        OUT=$(timeout 1800 $WRAP $EXEC -a "$ALGO" -n "$THREADS" --sf 100 $ARG $EXTRA 2>&1)
        t1=$(date +%s.%N)
        WALL=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.4f", b-a}')
        extract_star "$OUT"
        echo "$ALGO,$TAG,$CA,$TOTAL_TIME,$PURE_COMP,$MAT_TIME,$WRAP_PREP,$OS_MEM,$WALL" >> "$F"
        echo "[star] $ALGO $TAG CA=$CA TOTAL=$TOTAL_TIME WALL=$WALL"
      done
    done
  done
}

run_part_l3() {
  local F="$RES/l3_sensitivity.csv"; local ALGO BASE P R
  echo "Algorithm,L3_Ratio_Pct,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util,Wall_Sec" > "$F"
  for ALGO in NPO VJ-1B VJ-2B VJ-4B; do
    case "$ALGO" in
      NPO) BASE=$((1<<21));; VJ-1B) BASE=$((32*1024*1024));; VJ-2B) BASE=$((16*1024*1024));; VJ-4B) BASE=$((8*1024*1024));;
    esac
    for i in 0 1 2 3 4 5; do
      local TAG="${NUMA_TAGS[$i]}" WRAP="${NUMA_WRAPPERS[$i]}" ARG="${NUMA_ARGS[$i]}"
      for P in $(seq 10 10 200); do
        R=$(( BASE * P / 100 ))
        run_it "$ALGO" "$R" "$WRAP" "$ARG" ""
        echo "$ALGO,$P,$R,$TAG,$TIME,$TPS,$VMPEAK,$RSS,$UTIL,$WALL" >> "$F"
        echo "[l3] $ALGO P=$P R=$R $TAG TIME=$TIME"
      done
    done
  done
}

run_part_twotable() {
  local F="$RES/twotable_scaling.csv"; local ALGO R
  echo "Algorithm,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util,Wall_Sec" > "$F"
  for ALGO in NPO PRO RJ PRH PRHO VJ-1B VJ-2B VJ-4B PRVJ-1B m-pass m-way mpsm; do
    for i in 0 1 2 3 4 5; do
      local TAG="${NUMA_TAGS[$i]}" WRAP="${NUMA_WRAPPERS[$i]}" ARG="${NUMA_ARGS[$i]}"
      R=32
      while [ "$R" -le "$S_SIZE" ]; do
        run_it "$ALGO" "$R" "$WRAP" "$ARG" ""
        echo "$ALGO,$R,$TAG,$TIME,$TPS,$VMPEAK,$RSS,$UTIL,$WALL" >> "$F"
        echo "[tt] $ALGO R=$R $TAG TIME=$TIME WALL=$WALL"
        R=$((R*2))
      done
    done
  done
}

echo "RUN START $(date -Is)"
case "${1:-all}" in
  thread) run_part_thread;;
  starjoin) run_part_starjoin;;
  l3) run_part_l3;;
  twotable) run_part_twotable;;
  all) run_part_thread; run_part_starjoin; run_part_l3; run_part_twotable;;
esac
echo "RUN DONE $(date -Is)"
