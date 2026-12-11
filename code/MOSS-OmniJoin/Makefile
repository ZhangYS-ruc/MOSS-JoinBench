# ==============================================================================
# MOSS-OmniJoin Unified Makefile
# Target: TPDS/TKDE Open-Source Quality
# ==============================================================================

# ------------------------------------------------------------------------------
# 编译器与核心编译选项设定
# ------------------------------------------------------------------------------
CC        := gcc
CXX       := g++
# 假设我们统一使用 C11 标准，若是 C++ 则用 c++17
CFLAGS    := -std=gnu11 -Wall -pedantic -Wno-format 
CXXFLAGS  := -std=c++17 -Wall -pedantic -Wno-format

# 【性能核心设定】
# -O3: 开启最高等级优化
# -march=native: 针对当前物理机 CPU 架构开启 AVX-512/AVX2 等全部可用 SIMD 指令
# -flto=auto: 开启 Link-Time Optimization，打破 .c 文件壁垒，使得 hash 和 smj 的公共逻辑能够跨模块内联
# -fno-strict-aliasing: 内核开发中常存在强转(如通过指针直接强读 uint64_t)，关闭严格别名以防优化器误杀
OPT_FLAGS := -O3 $(if $(PORTABLE),-march=x86-64-v3,-march=native) -flto=auto -fno-strict-aliasing -g 
# OPT_FLAGS += -fprofile-generate # 【TODO: 后续进行 PGO 第一阶段时放开】
# OPT_FLAGS += -fprofile-use      # 【TODO: 后续进行 PGO 第二阶段时放开】

# ------------------------------------------------------------------------------
# 宏定义 (从原 automake 移植并整合)
# ------------------------------------------------------------------------------
# PADDED_BUCKET: 对齐桶以消除 False Sharing (缓存行伪共享)
# SKEW_HANDLING: 数据倾斜处理开关
# PREFETCH_NPJ: 开启软预取 (Software Prefetching)，对哈希探测极度重要
# SMJ_FANOUT: SMJ 第一层 radix fanout（默认 7=128；768 线程建议 10=1024 让所有线程参与 merge）
SMJ_FANOUT ?= 7
DEFINES   :=  -DPADDED_BUCKET=0 -DSKEW_HANDLING $(if $(NO_PREFETCH),,-DPREFETCH_NPJ) -DNRADIXBITS=$(SMJ_FANOUT)

# ------------------------------------------------------------------------------
# 目录与文件查找
# ------------------------------------------------------------------------------
# 重新规划目录结构，抽离公共组件
SRC_DIR   := src
INC_DIR   := include
OBJ_DIR   := build

# 包含路径：将底层公共库、hash_join和smj独立包含
INCLUDES  := -I$(INC_DIR) \
             -I$(INC_DIR)/hash \
             -I$(INC_DIR)/smj \
             -I$(INC_DIR)/common

# 收集所有 C 源码 (过滤掉原有的旧 main.c，统一到一个新的入口)
SRCS      := $(wildcard $(SRC_DIR)/common/*.c) \
             $(wildcard $(SRC_DIR)/hash/*.c) \
             $(wildcard $(SRC_DIR)/smj/*.c) \
             $(SRC_DIR)/main.c

# 替换为目标 .o 文件
OBJS      := $(patsubst $(SRC_DIR)/%.c, $(OBJ_DIR)/%.o, $(SRCS))

# ------------------------------------------------------------------------------
# 链接库
# ------------------------------------------------------------------------------
# -lnuma: 必须，用于 numa_alloc_onnode 等，保证内存与 CPU 物理映射
# -lpthread: 必须，多线程同步
LDFLAGS   := $(OPT_FLAGS)
LDLIBS    := -lnuma -lpthread -lm -lhwloc

# 目标执行文件
TARGET    := moss_omnijoin

# ------------------------------------------------------------------------------
# 构建规则
# ------------------------------------------------------------------------------
.PHONY: all clean distclean check dirs key8b

all: dirs $(TARGET)

dirs:
	@mkdir -p $(OBJ_DIR)/common
	@mkdir -p $(OBJ_DIR)/hash
	@mkdir -p $(OBJ_DIR)/smj

# 核心链接步骤
$(TARGET): $(OBJS)
	@echo "  [LD]      $@"
	@$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)
	@echo "================================================================"
	@echo " BUILD SUCCESSFUL: $(TARGET) is ready for execution."
	@echo "================================================================"

# 核心编译步骤
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c
	@echo "  [CC]      $<"
	@$(CC) $(CFLAGS) $(OPT_FLAGS) $(DEFINES) $(INCLUDES) -c $< -o $@

clean:
	@echo "  [CLEAN]   Removing build artifacts..."
	@rm -rf $(OBJ_DIR) $(TARGET)

distclean: clean
	@echo "  [CLEAN]   Removing all generated files..."
	@rm -f *~ core

# [G18] KEY_8B 变体统一由主源码树构建（不再使用旧的 key8b/ 副本）
key8b:
	@$(MAKE) clean
	@$(MAKE) TARGET=moss_omnijoin_key8b OBJ_DIR=build_key8b DEFINES="$(DEFINES) -DKEY_8B"
	@echo "  [KEY8B]  built ./moss_omnijoin_key8b from the main source tree"

check: $(TARGET)
	@echo "  [TEST]    Running smoke checks (determinism/cache/cardinality/edges)..."
	@bash tools/check_smoke.sh ./$(TARGET)