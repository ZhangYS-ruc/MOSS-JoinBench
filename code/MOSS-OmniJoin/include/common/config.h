#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

/**
 * @file    config.h
 * @brief   MOSS-OmniJoin 静态平台特性与系统级优化配置
 * 
 * 取代由 Autotools 动态生成的旧版 config.h。针对现代 Linux x86_64 
 * (GCC/Clang) 环境进行硬核微架构特性固化，彻底摆脱 ./configure 依赖。
 */

#ifndef MOSS_OMNIJOIN_CONFIG_H
#define MOSS_OMNIJOIN_CONFIG_H

/*=============================================================================
 * 1. 核心 POSIX & 线程同步特性支持 (零开销硬使能)
 *===========================================================================*/
#ifndef HAVE_PTHREAD_BARRIER_WAIT
#define HAVE_PTHREAD_BARRIER_WAIT 1
#endif

#ifndef HAVE_PTHREAD_ATTR_SETAFFINITY_NP
#define HAVE_PTHREAD_ATTR_SETAFFINITY_NP 1
#endif

#ifndef HAVE_GETTIMEOFDAY
#define HAVE_GETTIMEOFDAY 1
#endif

#ifndef HAVE_LIBPTHREAD
#define HAVE_LIBPTHREAD 1
#endif

#ifndef HAVE_LIBM
#define HAVE_LIBM 1
#endif

/*=============================================================================
 * 2. 标准 C99/C11 基础类型与头文件支持
 *===========================================================================*/
#define HAVE_INTTYPES_H 1
#define HAVE_STDINT_H   1
#define HAVE_STDIO_H    1
#define HAVE_STDLIB_H   1
#define HAVE_STRING_H   1
#define HAVE_STRINGS_H  1
#define HAVE_SYS_STAT_H 1
#define HAVE_SYS_TIME_H 1
#define HAVE_SYS_TYPES_H 1
#define HAVE_UNISTD_H   1
#define HAVE_MALLOC     1
#define HAVE_MEMSET     1
#define HAVE_POW        1
#define STDC_HEADERS    1

/*=============================================================================
 * 3. 关键字与编译器优化扩展
 *===========================================================================*/
#ifndef restrict
#define restrict __restrict__
#endif

/*=============================================================================
 * 4. MOSS-OmniJoin 项目元信息
 *===========================================================================*/
#define PACKAGE         "moss-omnijoin"
#define PACKAGE_NAME    "MOSS-OmniJoin Kernel"
#define PACKAGE_VERSION "1.0.0-TPDS"
#define PACKAGE_STRING  "MOSS-OmniJoin 1.0.0-TPDS (High-Performance In-Memory Engine)"

#endif /* MOSS_OMNIJOIN_CONFIG_H */