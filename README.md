# MOSS-JoinBench

Benchmark code and measurement artifacts for **MOSS-OmniJoin**, a memory-centric
in-memory join engine evaluated on a 2 x AMD EPYC 9965 (384C/768T, 4 NUMA nodes,
24 CCD x 32 MiB L3) server.

## Layout

- code/MOSS-OmniJoin/ - latest benchmark source (single version)
  - Makefile, src/, include/
  - run_tests.sh, run_tkde_experiments.sh - experiment drivers
- viewer/index.html - self-contained performance viewer (open directly in a browser)
- xlsx/AMD_CPU_New.xlsx - final workbook (15 sheets)

## Build

    cd code/MOSS-OmniJoin
    make -j

Dependencies: gcc, libnuma, pthread, libm, hwloc.

The Makefile defaults to -DPADDED_BUCKET=0 -DSKEW_HANDLING -DPREFETCH_NPJ
-DNRADIXBITS=7. Use DEFINES=... to override for a specific experiment; see the
workbook notes and the experiment scripts.

## Run

    ./moss_omnijoin -a NPO -n 768 -r 1073741824 -s 1073741824       -x 12345 -y 54321 --thp

Use --help is intentionally minimal in this build; the experiment drivers contain
the full parameter matrices used for the workbook.

## Workbook / viewer notes

- Table 2 (TwoTable Join) uses Time_Best as the reported time (Time_Mean is set
  equal to Time_Best) because a few repetitions showed single-run stalls.
- NoPrefetch is only a real code-level switch for NPO, VJ-1B, VJ-2B, VJ-4B and
  PRVJ-1B. For PRO, RJ, PRH, PRHO, m-pass, m-way and mpsm the NoPrefetch rows are
  marked N/A rather than presented as a valid contrast.
- Table 6 EqualTableJoin is the capacity test for equal-size R=S joins (int32,
  R=2^28..2^31), not a prefetch comparison.
- The viewer is a static HTML file; no server is required.

## Hardware / measurement

- 2 x AMD EPYC 9965, 384 cores / 768 threads, 4 NUMA nodes, 24 CCDs.
- THP: 4KB -> enabled=never; 2MB -> enabled=madvise, defrag=madvise.
- Seeds: R=12345, S=54321; S=2^30 tuples unless a table states otherwise.

No credentials or server-specific passwords are included in this repository.
