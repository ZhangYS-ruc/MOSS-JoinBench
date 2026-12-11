#!/bin/bash
# TKDE Experiments Automation Script for MOSS-OmniJoin on AMD EPYC 9965
# Author: MOSS-OmniJoin Team (Hardware-Software Co-design)

# [防御性编程] 遇到未定义变量即刻停止
set -u

EXEC="${EXEC:-./moss_omnijoin}"
THREADS=${THREADS:-768}
S_SIZE=${S_SIZE:-1073741824}
SWEEP_R_SIZE=${SWEEP_R_SIZE:-1073741824}
SF=${SF:-100}
LOG_DIR="${LOG_DIR:-./tkde_results}"

mkdir -p "${LOG_DIR}"

echo "========================================================="
echo " Starting TKDE Experiments on AMD EPYC 9965 (768 Threads)"
echo "========================================================="

# [G17] 原 sed 为不匹配的空操作，已删除（脚本不再原地改源文件）

# =============================================================================
# 全局 NUMA 测试矩阵注册
# =============================================================================
NUMA_TAGS=("baseline" "basic-numa" "numa-aware" "bind-0-2" "interleave-0-3" "bind-0-0")
NUMA_WRAPPERS=("" "" "" "numactl --cpunodebind=0 --preferred=2" "numactl --interleave=0-3" "numactl --cpunodebind=0 --preferred=0")
NUMA_ARGS=("" "--basic-numa" "--numa-aware" "" "" "")

# =============================================================================
# 工业级鲁棒性性能指标提取器
# =============================================================================
extract_metrics() {
    local RAW_OUT="$1"
    local CURRENT_R="$2"

    TIME=$(echo "$RAW_OUT" | grep "ALGO WRAPPER WALL-CLOCK" | awk -F':' '{print $2}' | awk '{print $1}')
    if [ -z "${TIME:-}" ]; then
        TIME=$(echo "$RAW_OUT" | grep "Join Total Compute Time" | awk -F'=' '{print $2}' | awk '{print $1}')
    fi

    TPS="N/A"
    if [ -n "${TIME:-}" ] && [ "${TIME}" != "0.0000" ] && [[ "${TIME}" =~ ^[0-9]+(\.[0-9]+)?$ ]]; then
        # [CRITICAL FIX]: 统一使用 S表尺寸(探针侧) 并除以 2^20 (1048576) 来计算真实的 MTps
        TPS=$(awk -v s=$S_SIZE -v t=$TIME 'BEGIN {printf "%.4f", (s / t) / 1048576}')
    fi

    VMPEAK=$(echo "$RAW_OUT" | grep "TOTAL-MEM-USE-MB:" | awk -F':' '{print $2}' | awk '{print $1}')
    RSS=$(echo "$RAW_OUT" | grep "MEM-RSS-MB:" | awk -F':' '{print $2}' | awk '{print $1}')
    UTIL=$(echo "$RAW_OUT" | grep "MEM-UTILIZATION:" | awk -F':' '{print $2}' | awk '{print $1}')
    
    TIME=${TIME:-"N/A"}
    VMPEAK=${VMPEAK:-"N/A"}
    RSS=${RSS:-"N/A"}
    UTIL=${UTIL:-"N/A"}
}

# [NEW] 专用于解析 StarJoin 复杂分解时间的精准定界提取器
extract_star_metrics() {
    local RAW_OUT="$1"
    
    TOTAL_TIME=$(echo "$RAW_OUT" | grep "Total Wall-Clock Time" | awk -F':' '{print $2}' | awk '{print $1}')
    PURE_COMP=$(echo "$RAW_OUT" | grep "1. Pure Compute Time" | awk -F':' '{print $2}' | awk '{print $1}')
    MAT_TIME=$(echo "$RAW_OUT" | grep "2. Materialization Time" | awk -F':' '{print $2}' | awk '{print $1}')
    WRAP_PREP=$(echo "$RAW_OUT" | grep "3. Data Wrapper Prep" | awk -F':' '{print $2}' | awk '{print $1}')
    
    # 兼容 Pipeline 算法缺失物化导致的 OS Mem 行号上移 (匹配 3. 或者 4. 开头的项)
    OS_MEM=$(echo "$RAW_OUT" | grep -E "(3|4)\. OS Mem Alloc/Free" | awk -F':' '{print $2}' | awk '{print $1}')

    TOTAL_TIME=${TOTAL_TIME:-"0.0000"}
    PURE_COMP=${PURE_COMP:-"0.0000"}
    MAT_TIME=${MAT_TIME:-"0.0000"}
    WRAP_PREP=${WRAP_PREP:-"0.0000"}
    OS_MEM=${OS_MEM:-"0.0000"}
}

# =============================================================================
# 拓扑感知 JIT 参数提取与实时重编译模块 (Topology-Aware Auto-Tuning)
# =============================================================================
NPJ_HEADER_PATH="include/hash/npj_params.h"
PRJ_HEADER_PATH="include/hash/prj_params.h"
VJ_C_PATH="src/hash/vector_join.c"

SMJ_CMD_FLAGS=""

apply_golden_and_compile() {
    local TGT_ALGO="$1"
    local TGT_NUMA="$2"
    
    local SEARCH_NUMA="$TGT_NUMA"
    if [[ "$TGT_NUMA" == "bind-0-2" || "$TGT_NUMA" == "interleave-0-3" || "$TGT_NUMA" == "bind-0-0" ]]; then
        SEARCH_NUMA="baseline"
    fi
    
    local BEST_PD=16
    local BEST_BS=4
    local BEST_RB=14
    local BEST_NP=2
    local BEST_PBS=256
    local BEST_PRVJ_RB=8
    SMJ_CMD_FLAGS=""

    if [[ "$TGT_ALGO" == "NPO" || "$TGT_ALGO" == "NPO_st" ]]; then
        local ROW=$(tail -n +2 "${LOG_DIR}/part1_npo_parameter_sweep.csv" 2>/dev/null | awk -F',' -v t="$SEARCH_NUMA" '$1==t && $5!="N/A" {print $0}' | sort -t',' -k5 -nr | head -n 1)
        if [ -n "$ROW" ]; then
            BEST_PD=$(echo "$ROW" | cut -d',' -f2)
            BEST_BS=$(echo "$ROW" | cut -d',' -f3)
        fi
    elif [[ "$TGT_ALGO" == "PRO" || "$TGT_ALGO" == "RJ" || "$TGT_ALGO" == "PRH" || "$TGT_ALGO" == "PRHO" ]]; then
        local ROW=$(tail -n +2 "${LOG_DIR}/part1_radix_parameter_sweep.csv" 2>/dev/null | awk -F',' -v a="$TGT_ALGO" -v t="$SEARCH_NUMA" '$1==a && $2==t && $7!="N/A" {print $0}' | sort -t',' -k7 -nr | head -n 1)
        if [ -n "$ROW" ]; then
            BEST_RB=$(echo "$ROW" | cut -d',' -f3)
            BEST_NP=$(echo "$ROW" | cut -d',' -f4)
            BEST_PBS=$(echo "$ROW" | cut -d',' -f5)
        fi
    elif [[ "$TGT_ALGO" == "VJ-1B" || "$TGT_ALGO" == "VJ-2B" || "$TGT_ALGO" == "VJ-4B" || "$TGT_ALGO" == "PRVJ-1B" ]]; then
        local ROW=$(tail -n +2 "${LOG_DIR}/part1_vj_parameter_sweep.csv" 2>/dev/null | awk -F',' -v a="$TGT_ALGO" -v t="$SEARCH_NUMA" '$1==a && $2==t && $6!="N/A" {print $0}' | sort -t',' -k6 -nr | head -n 1)
        if [ -n "$ROW" ]; then
            BEST_PD=$(echo "$ROW" | cut -d',' -f3)
            BEST_PRVJ_RB=$(echo "$ROW" | cut -d',' -f4)
        fi
    elif [[ "$TGT_ALGO" == "mpsm" || "$TGT_ALGO" == "m-pass" || "$TGT_ALGO" == "m-way" ]]; then
        local ROW=$(tail -n +2 "${LOG_DIR}/part1_smj_parameter_sweep.csv" 2>/dev/null | awk -F',' -v a="$TGT_ALGO" -v t="$SEARCH_NUMA" '$1==a && $2==t && $6!="N/A" {print $0}' | sort -t',' -k6 -nr | head -n 1)
        if [ -n "$ROW" ]; then
            local S_ENG=$(echo "$ROW" | cut -d',' -f3)
            local M_ENG=$(echo "$ROW" | cut -d',' -f4)
            [ "$S_ENG" == "Scalar" ] && SMJ_CMD_FLAGS="--scalarsort"
            [ "$M_ENG" == "Scalar" ] && SMJ_CMD_FLAGS="$SMJ_CMD_FLAGS --scalarmerge"
        fi
    fi

    sed -i "s/#define PREFETCH_DISTANCE .*/#define PREFETCH_DISTANCE ${BEST_PD}/g" ${NPJ_HEADER_PATH}
    sed -i "s/#define BUCKET_SIZE .*/#define BUCKET_SIZE ${BEST_BS}/g" ${NPJ_HEADER_PATH}
    if [ "$BEST_PD" -gt 0 ]; then sed -i "s/\/\* #define PREFETCH_NPJ \*\//#define PREFETCH_NPJ/g" ${NPJ_HEADER_PATH}; else sed -i "s/#define PREFETCH_NPJ/\/\* #define PREFETCH_NPJ \*\//g" ${NPJ_HEADER_PATH}; fi
    sed -i "s/#define NUM_RADIX_BITS .*/#define NUM_RADIX_BITS ${BEST_RB}/g" ${PRJ_HEADER_PATH}
    sed -i "s/#define NUM_PASSES .*/#define NUM_PASSES ${BEST_NP}/g" ${PRJ_HEADER_PATH}
    sed -i "s/#define PROBE_BUFFER_SIZE .*/#define PROBE_BUFFER_SIZE ${BEST_PBS}/g" ${PRJ_HEADER_PATH}
    sed -i "s/#define PRVJ_RADIX_BITS .*/#define PRVJ_RADIX_BITS ${BEST_PRVJ_RB}/g" ${VJ_C_PATH}

    make -j$(nproc) > /dev/null 2>&1
}


# # # =============================================================================
# # # PHASE 1: PARAMETER SWEEP (Auto-Tuning Phase)
# # # =============================================================================

# # -----------------------------------------------------------------------------
# # Part 1.0: NPO Parameter Sweep
# # -----------------------------------------------------------------------------
# echo "[PART 1.0] Running NPO Parameter Sweep..."
# NPO_PARAM_LOG="${LOG_DIR}/part1_npo_parameter_sweep.csv"
# echo "NUMA_Mode,Prefetch_Dist,Bucket_Size,Time_Sec,Throughput_MTps" > "${NPO_PARAM_LOG}"

# PREFETCH_DISTANCES=(0 4 8 16 32)
# BUCKET_SIZES=(2 4 8 16)
# NUMA_MODES=("baseline" "--basic-numa" "--numa-aware")
# NUMA_SWEEP_ARGS=("" "--basic-numa" "--numa-aware")

# for i in "${!NUMA_MODES[@]}"; do
#     NUMA_TAG="${NUMA_MODES[$i]}"
#     ARG="${NUMA_SWEEP_ARGS[$i]}"
#     for PD in "${PREFETCH_DISTANCES[@]}"; do
#         for BS in "${BUCKET_SIZES[@]}"; do
#             sed -i "s/#define PREFETCH_DISTANCE .*/#define PREFETCH_DISTANCE ${PD}/g" ${NPJ_HEADER_PATH}
#             sed -i "s/#define BUCKET_SIZE .*/#define BUCKET_SIZE ${BS}/g" ${NPJ_HEADER_PATH}
#             if [ "$PD" -gt 0 ]; then sed -i "s/\/\* #define PREFETCH_NPJ \*\//#define PREFETCH_NPJ/g" ${NPJ_HEADER_PATH}; else sed -i "s/#define PREFETCH_NPJ/\/\* #define PREFETCH_NPJ \*\//g" ${NPJ_HEADER_PATH}; fi
            
#             make clean > /dev/null 2>&1 && make -j$(nproc) > /dev/null 2>&1
#             OUTPUT=$(${EXEC} -a NPO -n ${THREADS} -r ${SWEEP_R_SIZE} -s ${S_SIZE} ${ARG})
            
#             extract_metrics "$OUTPUT" "$SWEEP_R_SIZE"
#             echo "${NUMA_TAG},${PD},${BS},${TIME},${TPS}" >> "${NPO_PARAM_LOG}"
#         done
#     done
# done

# # -----------------------------------------------------------------------------
# # Part 1.1: Radix Join Parameter Sweep (With PROBE_BUFFER_SIZE)
# # -----------------------------------------------------------------------------
# echo "[PART 1.1] Running Radix Join Parameter Sweep..."
# RADIX_PARAM_LOG="${LOG_DIR}/part1_radix_parameter_sweep.csv"
# echo "Algorithm,NUMA_Mode,Num_Radix_Bits,Num_Passes,Probe_Buffer_Size,Time_Sec,Throughput_MTps" > "${RADIX_PARAM_LOG}"

# RADIX_BITS=(14 16 18 20)
# PASSES=(2)
# PROBE_BUFFERS=(64 128 256 512 1024)
# RADIX_ALGOS=("PRO" "RJ" "PRH" "PRHO")

# for RB in "${RADIX_BITS[@]}"; do
#     for NP in "${PASSES[@]}"; do
#         for PBS in "${PROBE_BUFFERS[@]}"; do
            
#             sed -i "s/#define NUM_RADIX_BITS .*/#define NUM_RADIX_BITS ${RB}/g" ${PRJ_HEADER_PATH}
#             sed -i "s/#define NUM_PASSES .*/#define NUM_PASSES ${NP}/g" ${PRJ_HEADER_PATH}
#             sed -i "s/#define PROBE_BUFFER_SIZE .*/#define PROBE_BUFFER_SIZE ${PBS}/g" ${PRJ_HEADER_PATH}
#             make clean > /dev/null 2>&1 && make -j$(nproc) > /dev/null 2>&1

#             for ALGO in "${RADIX_ALGOS[@]}"; do
#                 if [ "$ALGO" != "PRHO" ] && [ "$PBS" != "256" ]; then continue; fi

#                 for i in "${!NUMA_MODES[@]}"; do
#                     NUMA_TAG="${NUMA_MODES[$i]}"
#                     ARG="${NUMA_SWEEP_ARGS[$i]}"
#                     OUTPUT=$(${EXEC} -a ${ALGO} -n ${THREADS} -r ${SWEEP_R_SIZE} -s ${S_SIZE} ${ARG})
#                     extract_metrics "$OUTPUT" "$SWEEP_R_SIZE"
#                     echo "${ALGO},${NUMA_TAG},${RB},${NP},${PBS},${TIME},${TPS}" >> "${RADIX_PARAM_LOG}"
#                 done
#             done
#         done
#     done
# done

# # -----------------------------------------------------------------------------
# # Part 1.2: Vector Join Parameter Sweep
# # -----------------------------------------------------------------------------
# echo "[PART 1.2] Running Vector Join Parameter Sweep..."
# VJ_PARAM_LOG="${LOG_DIR}/part1_vj_parameter_sweep.csv"
# echo "Algorithm,NUMA_Mode,Prefetch_Dist,PRVJ_Radix_Bits,Time_Sec,Throughput_MTps" > "${VJ_PARAM_LOG}"
# PRVJ_RADIX_BITS=(8 10 12 14)
# VJ_ALGOS=("VJ-1B" "VJ-2B" "VJ-4B" "PRVJ-1B")

# for PD in "${PREFETCH_DISTANCES[@]}"; do
#     for RB in "${PRVJ_RADIX_BITS[@]}"; do
#         sed -i "s/#define PREFETCH_DISTANCE .*/#define PREFETCH_DISTANCE ${PD}/g" ${NPJ_HEADER_PATH}
#         if [ "$PD" -gt 0 ]; then sed -i "s/\/\* #define PREFETCH_NPJ \*\//#define PREFETCH_NPJ/g" ${NPJ_HEADER_PATH}; else sed -i "s/#define PREFETCH_NPJ/\/\* #define PREFETCH_NPJ \*\//g" ${NPJ_HEADER_PATH}; fi
#         sed -i "s/#define PRVJ_RADIX_BITS .*/#define PRVJ_RADIX_BITS ${RB}/g" ${VJ_C_PATH}
#         make clean > /dev/null 2>&1 && make -j$(nproc) > /dev/null 2>&1

#         for ALGO in "${VJ_ALGOS[@]}"; do
#             if [ "$ALGO" != "PRVJ-1B" ] && [ "$RB" != "${PRVJ_RADIX_BITS[0]}" ]; then continue; fi
#             for i in "${!NUMA_MODES[@]}"; do
#                 NUMA_TAG="${NUMA_MODES[$i]}"
#                 ARG="${NUMA_SWEEP_ARGS[$i]}"
#                 OUTPUT=$(${EXEC} -a ${ALGO} -n ${THREADS} -r ${SWEEP_R_SIZE} -s ${S_SIZE} ${ARG})
#                 extract_metrics "$OUTPUT" "$SWEEP_R_SIZE"
#                 echo "${ALGO},${NUMA_TAG},${PD},${RB},${TIME},${TPS}" >> "${VJ_PARAM_LOG}"
#             done
#         done
#     done
# done

# # -----------------------------------------------------------------------------
# # Part 1.3: Sort-Merge Join Family Parameter Sweep
# # -----------------------------------------------------------------------------
# echo "[PART 1.3] Running Sort-Merge Join Hardware Config Sweep..."
# SMJ_PARAM_LOG="${LOG_DIR}/part1_smj_parameter_sweep.csv"
# echo "Algorithm,NUMA_Mode,Sort_Engine,Merge_Engine,Time_Sec,Throughput_MTps" > "${SMJ_PARAM_LOG}"
# SMJ_ALGOS=("m-pass" "m-way" "mpsm")
# SORT_FLAGS=("" "--scalarsort")
# MERGE_FLAGS=("" "--scalarmerge")

# for ALGO in "${SMJ_ALGOS[@]}"; do
#     for i in "${!NUMA_MODES[@]}"; do
#         NUMA_TAG="${NUMA_MODES[$i]}"
#         ARG="${NUMA_SWEEP_ARGS[$i]}"
#         for S_FLAG in "${SORT_FLAGS[@]}"; do
#             for M_FLAG in "${MERGE_FLAGS[@]}"; do
#                 SORT_TAG="AVX"
#                 [ "$S_FLAG" == "--scalarsort" ] && SORT_TAG="Scalar"
#                 MERGE_TAG="AVX"
#                 [ "$M_FLAG" == "--scalarmerge" ] && MERGE_TAG="Scalar"
#                 OUTPUT=$(${EXEC} -a ${ALGO} -n ${THREADS} -r ${SWEEP_R_SIZE} -s ${S_SIZE} ${ARG} ${S_FLAG} ${M_FLAG})
#                 extract_metrics "$OUTPUT" "$SWEEP_R_SIZE"
#                 echo "${ALGO},${NUMA_TAG},${SORT_TAG},${MERGE_TAG},${TIME},${TPS}" >> "${SMJ_PARAM_LOG}"
#             done
#         done
#     done
# done


# # =============================================================================
# # PHASE 3: SCALABILITY & TOPOLOGY (Using JIT Golden Kernel)
# # =============================================================================
# ALL_ALGORITHMS=("NPO" "PRO" "RJ" "PRH" "PRHO" "VJ-1B" "VJ-2B" "VJ-4B" "PRVJ-1B" "m-pass" "m-way" "mpsm")

# # -----------------------------------------------------------------------------
# # Part 1.4: Two-Table Joins - Scalability & NUMA Impact
# # -----------------------------------------------------------------------------
# echo "[PART 1.4] Running Scalability Test across 6 NUMA Topologies..."
# PART1_4_LOG="${LOG_DIR}/part1_4_twotable_scaling.csv"
# echo "Algorithm,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util" > "${PART1_4_LOG}"

# for ALGO in "${ALL_ALGORITHMS[@]}"; do
#     for i in "${!NUMA_TAGS[@]}"; do
#         TAG="${NUMA_TAGS[$i]}"
#         WRAPPER="${NUMA_WRAPPERS[$i]}"
#         ARG="${NUMA_ARGS[$i]}"
        
#         # echo ">> Auto-Tuning Kernel for ${ALGO} under ${TAG} ..."
#         # apply_golden_and_compile "$ALGO" "$TAG"
        
#         for (( R=32; R<=S_SIZE; R*=2 )); do
#             RUNTIME_FLAGS="${ARG}"
#             if [[ "$ALGO" == "mpsm" || "$ALGO" == "m-pass" || "$ALGO" == "m-way" ]]; then
#                 RUNTIME_FLAGS="${ARG} ${SMJ_CMD_FLAGS}"
#             fi

#             echo "Running: $ALGO | R=$R | S=$S_SIZE | NUMA=$TAG"
#             OUTPUT=$(${WRAPPER} ${EXEC} -a ${ALGO} -n ${THREADS} -r ${R} -s ${S_SIZE} ${RUNTIME_FLAGS})
            
#             extract_metrics "$OUTPUT" "$R"
#             echo "${ALGO},${R},${TAG},${TIME},${TPS},${VMPEAK},${RSS},${UTIL}" >> "${PART1_4_LOG}"
#         done
#     done
# done

# # -----------------------------------------------------------------------------
# # Part 1.5: 2MB HugePages Test Sandbox (Equivalent to Part 1.4)
# # -----------------------------------------------------------------------------
# echo "[PART 1.5] Initializing Transparent HugePages Sandbox (THP Always)..."
# PART1_5_LOG="${LOG_DIR}/part1_5_hugepage_scaling.csv"
# echo "Algorithm,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util" > "${PART1_5_LOG}"

# echo "***REDACTED***" | sudo -S bash -c 'echo always > /sys/kernel/mm/transparent_hugepage/enabled' > /dev/null 2>&1
# echo "***REDACTED***" | sudo -S bash -c 'echo always > /sys/kernel/mm/transparent_hugepage/defrag' > /dev/null 2>&1

# for ALGO in "${ALL_ALGORITHMS[@]}"; do
#     for i in "${!NUMA_TAGS[@]}"; do
#         TAG="${NUMA_TAGS[$i]}"
#         WRAPPER="${NUMA_WRAPPERS[$i]}"
#         ARG="${NUMA_ARGS[$i]}"
        
#         # apply_golden_and_compile "$ALGO" "$TAG"
        
#         for (( R=32; R<=S_SIZE; R*=2 )); do
#             RUNTIME_FLAGS="${ARG}"
#             if [[ "$ALGO" == "mpsm" || "$ALGO" == "m-pass" || "$ALGO" == "m-way" ]]; then
#                 RUNTIME_FLAGS="${ARG} ${SMJ_CMD_FLAGS}"
#             fi

#             echo "[HUGEPAGES] Running: $ALGO | R=$R | S=$S_SIZE | NUMA=$TAG"
#             OUTPUT=$(${WRAPPER} ${EXEC} -a ${ALGO} -n ${THREADS} -r ${R} -s ${S_SIZE} ${RUNTIME_FLAGS})
            
#             extract_metrics "$OUTPUT" "$R"
#             echo "${ALGO},${R},${TAG},${TIME},${TPS},${VMPEAK},${RSS},${UTIL}" >> "${PART1_5_LOG}"
#         done
#     done
# done

# echo ">> Restoring Original OS HugePage Policies..."
# echo "***REDACTED***" | sudo -S bash -c 'echo madvise > /sys/kernel/mm/transparent_hugepage/enabled' > /dev/null 2>&1
# echo "***REDACTED***" | sudo -S bash -c 'echo madvise > /sys/kernel/mm/transparent_hugepage/defrag' > /dev/null 2>&1

# # -----------------------------------------------------------------------------
# #  Part 1.6: L3 Cache Sensitivity Analysis (Standard Pages)
# # -----------------------------------------------------------------------------
# echo "[PART 1.6] Running L3 Cache Sensitivity Test (10% to 200% Capacity)..."
# PART1_6_LOG="${LOG_DIR}/part1_6_l3_sensitivity.csv"
# echo "Algorithm,L3_Ratio_Pct,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util" > "${PART1_6_LOG}"

# # 限定仅对核心的 4 种无分区/向量算法进行极高分辨率的 L3 Footprint 刺透测试
# L3_TARGET_ALGOS=("NPO" "VJ-1B" "VJ-2B" "VJ-4B")

# for ALGO in "${L3_TARGET_ALGOS[@]}"; do
#     for i in "${!NUMA_TAGS[@]}"; do
#         TAG="${NUMA_TAGS[$i]}"
#         WRAPPER="${NUMA_WRAPPERS[$i]}"
#         ARG="${NUMA_ARGS[$i]}"
        
#         apply_golden_and_compile "$ALGO" "$TAG"
        
#         # [核心架构逻辑]: 依据数据结构的密度特征，反推占用 32MB L3 Cache 所需的精确 R 表基数 (100% Load)
#         BASE_R_100=0
#         case "$ALGO" in
#             "NPO")   BASE_R_100=$(( 1 << 21 )) ;;            # 2,097,152 行 (根据实验测算，哈希结构膨胀约占 32MB)
#             "VJ-1B") BASE_R_100=$(( 32 * 1024 * 1024 )) ;;   # 33,554,432 行 (每行索引占 1 Byte)
#             "VJ-2B") BASE_R_100=$(( 16 * 1024 * 1024 )) ;;   # 16,777,216 行 (每行索引占 2 Bytes)
#             "VJ-4B") BASE_R_100=$((  8 * 1024 * 1024 )) ;;   #  8,388,608 行 (每行索引占 4 Bytes)
#         esac

#         for PERCENT in $(seq 10 10 200); do
#             # 动态计算不同算法在该百分比下的确切元组数
#             R=$(( BASE_R_100 * PERCENT / 100 ))
            
#             RUNTIME_FLAGS="${ARG}"
            
#             echo "Running: $ALGO | L3_Ratio=${PERCENT}% | R=$R | S=$S_SIZE | NUMA=$TAG"
#             OUTPUT=$(${WRAPPER} ${EXEC} -a ${ALGO} -n ${THREADS} -r ${R} -s ${S_SIZE} ${RUNTIME_FLAGS})
            
#             extract_metrics "$OUTPUT" "$R"
#             echo "${ALGO},${PERCENT},${R},${TAG},${TIME},${TPS},${VMPEAK},${RSS},${UTIL}" >> "${PART1_6_LOG}"
#         done
#     done
# done

# # -----------------------------------------------------------------------------
# #  Part 1.7: L3 Cache Sensitivity Analysis under HugePages
# # -----------------------------------------------------------------------------
# echo "[PART 1.7] Initializing Transparent HugePages Sandbox for L3 Sensitivity..."
# PART1_7_LOG="${LOG_DIR}/part1_7_hugepage_l3_sensitivity.csv"
# echo "Algorithm,L3_Ratio_Pct,R_Size,NUMA_Mode,Time_Sec,Throughput_MTps,VmPeak_MB,RSS_MB,Mem_Util" > "${PART1_7_LOG}"

# # 激活 OS 沙盒大页
# echo "***REDACTED***" | sudo -S bash -c 'echo always > /sys/kernel/mm/transparent_hugepage/enabled' > /dev/null 2>&1
# echo "***REDACTED***" | sudo -S bash -c 'echo always > /sys/kernel/mm/transparent_hugepage/defrag' > /dev/null 2>&1

# for ALGO in "${L3_TARGET_ALGOS[@]}"; do
#     for i in "${!NUMA_TAGS[@]}"; do
#         TAG="${NUMA_TAGS[$i]}"
#         WRAPPER="${NUMA_WRAPPERS[$i]}"
#         ARG="${NUMA_ARGS[$i]}"
        
#         apply_golden_and_compile "$ALGO" "$TAG"
        
#         # 同样提取基于 32MB L3 架构的 100% 负载基准线
#         BASE_R_100=0
#         case "$ALGO" in
#             "NPO")   BASE_R_100=$(( 1 << 21 )) ;;
#             "VJ-1B") BASE_R_100=$(( 32 * 1024 * 1024 )) ;;
#             "VJ-2B") BASE_R_100=$(( 16 * 1024 * 1024 )) ;;
#             "VJ-4B") BASE_R_100=$((  8 * 1024 * 1024 )) ;;
#         esac

#         for PERCENT in $(seq 10 10 200); do
#             R=$(( BASE_R_100 * PERCENT / 100 ))
            
#             RUNTIME_FLAGS="${ARG}"

#             echo "[HUGEPAGES] Running: $ALGO | L3_Ratio=${PERCENT}% | R=$R | S=$S_SIZE | NUMA=$TAG"
#             OUTPUT=$(${WRAPPER} ${EXEC} -a ${ALGO} -n ${THREADS} -r ${R} -s ${S_SIZE} ${RUNTIME_FLAGS})
            
#             extract_metrics "$OUTPUT" "$R"
#             echo "${ALGO},${PERCENT},${R},${TAG},${TIME},${TPS},${VMPEAK},${RSS},${UTIL}" >> "${PART1_7_LOG}"
#         done
#     done
# done

# echo ">> Restoring Original OS HugePage Policies..."
# echo "***REDACTED***" | sudo -S bash -c 'echo madvise > /sys/kernel/mm/transparent_hugepage/enabled' > /dev/null 2>&1
# echo "***REDACTED***" | sudo -S bash -c 'echo madvise > /sys/kernel/mm/transparent_hugepage/defrag' > /dev/null 2>&1


# =============================================================================
# PART 4: Star Join Grouping Scalability (Vectorized + Hardware Thresholds)
# =============================================================================
echo "[PART 4] Running StarJoin Grouping Scalability Test (L1/L2 -> L3 -> Global Atomics)..."
PART4_LOG="${LOG_DIR}/part4_starjoin_grouping_scaling.csv"
echo "Algorithm,Mode,Topology,Total_Groups,Groups_O,Groups_PS,Time_Sec,Pure_Compute_Sec,Throughput_MTps" > "${PART4_LOG}"

STAR_ALGOS=("starjoin-npo" "starjoin-vj" "starjoin-pro")

# 分组范围控制：从 2^5 (32 组) 递增到 2^28 (~2.68 亿组，突破所有芯片缓存上限)
for EXP in $(seq 5 2 28); do
    G_O=$(( 1 << (EXP / 2) ))
    G_PS=$(( 1 << (EXP - (EXP / 2)) ))
    TOTAL_GROUPS=$(( G_O * G_PS ))
    
    for ALGO in "${STAR_ALGOS[@]}"; do
        
        # 判断所用算法的类别并设定对应标记
        MODE_STR="N/A"
        EXTRA_ARGS=""
        if [ "$ALGO" == "starjoin-vj" ]; then
            MODE_STR="Vectorized"
            EXTRA_ARGS="--vj-mode=1"
        elif [ "$ALGO" == "starjoin-npo" ]; then
            MODE_STR="HashChain"
        elif [ "$ALGO" == "starjoin-pro" ]; then
            MODE_STR="RadixMat"
        fi

        # 对比纯 NUMA 感知与 Chiplet 物理拓扑感知的性能衰减隔离能力
        for TOPO_FLAG in "--numa-aware" "--chiplet-aware -c 16 --numa-aware"; do
            TOPO_NAME="NUMA_Only"
            if [[ "$TOPO_FLAG" == *"--chiplet-aware"* ]]; then TOPO_NAME="Chiplet+NUMA"; fi
            
            echo ">> Execution: ${ALGO} | TotalGroups=${TOTAL_GROUPS} | ${TOPO_NAME}"
            
            OUTPUT=$(${EXEC} -a ${ALGO} -f 100 -n ${THREADS} \
                --groups-O=${G_O} --groups-PS=${G_PS} \
                --sel-O=100 --sel-PS=100 \
                ${EXTRA_ARGS} ${TOPO_FLAG})
            
            extract_star_metrics "$OUTPUT"
            
            # 精准截取 StarJoin 全局吞吐量指标
            TPS_RAW=$(echo "$OUTPUT" | grep "GLOBAL THROUGHPUT" | awk -F':' '{print $2}' | awk '{print $1}')
            TPS="0.0000"
            if [ -n "$TPS_RAW" ]; then
                # [CRITICAL FIX]: 统一使用 2^20 (1048576) 作为 Mega 转换基准
                TPS=$(awk -v tps="$TPS_RAW" 'BEGIN {printf "%.4f", tps / 1048576}')
            fi
            
            echo "${ALGO},${MODE_STR},${TOPO_NAME},${TOTAL_GROUPS},${G_O},${G_PS},${TOTAL_TIME},${PURE_COMP},${TPS}" >> "${PART4_LOG}"
        done
    done
done


# =============================================================================
#  PART 5: Star Join Selectivity 2D Sweep & Pipeline Execution Mode Comparison
# =============================================================================
echo "[PART 5] Running StarJoin 2D Selectivity & Execution Mode Sweep..."
PART5_LOG="${LOG_DIR}/part5_starjoin_selectivity_sweep.csv"
echo "Algorithm,Mode,Topology,Sel_O_Pct,Sel_PS_Pct,Time_Sec,Pure_Compute_Sec,Throughput_MTps" > "${PART5_LOG}"

# 锁定一个可恰好放置于 L3 Cache 的理想分组规模 (~8MB)
FIXED_G_O=1000
FIXED_G_PS=10000

for MODE in 0 1; do
    MODE_NAME="Row-Based"
    if [ "$MODE" -eq 1 ]; then MODE_NAME="Vectorized"; fi
    
    for TOPO_FLAG in "--numa-aware" "--chiplet-aware -c 16 --numa-aware"; do
        TOPO_NAME="NUMA_Only"
        if [[ "$TOPO_FLAG" == *"--chiplet-aware"* ]]; then TOPO_NAME="Chiplet+NUMA"; fi
        
        # 形成选择率的二维笛卡尔积测试网格 (10% to 100%, 步长 10)
        for SEL_O in $(seq 10 10 100); do
            for SEL_PS in $(seq 10 10 100); do
                echo ">> Execution: starjoin-vj | Mode=${MODE_NAME} | Sel_O=${SEL_O}% | Sel_PS=${SEL_PS}% | ${TOPO_NAME}"
                
                OUTPUT=$(${EXEC} -a starjoin-vj -f 100 -n ${THREADS} \
                    --groups-O=${FIXED_G_O} --groups-PS=${FIXED_G_PS} \
                    --sel-O=${SEL_O} --sel-PS=${SEL_PS} \
                    --vj-mode=${MODE} ${TOPO_FLAG})
                
                extract_star_metrics "$OUTPUT"
                
                TPS_RAW=$(echo "$OUTPUT" | grep "GLOBAL THROUGHPUT" | awk -F':' '{print $2}' | awk '{print $1}')
                TPS="0.0000"
                if [ -n "$TPS_RAW" ]; then
      
                    TPS=$(awk -v tps="$TPS_RAW" 'BEGIN {printf "%.4f", tps / 1048576}')
                fi
                
                echo "starjoin-vj,${MODE_NAME},${TOPO_NAME},${SEL_O},${SEL_PS},${TOTAL_TIME},${PURE_COMP},${TPS}" >> "${PART5_LOG}"
            done
        done
    done
done

echo "========================================================="
echo " Complete Testing Pipeline Finished! Results saved in ${LOG_DIR}"
echo "========================================================="
