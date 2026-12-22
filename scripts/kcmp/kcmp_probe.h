// Probes of the kernel comparison, after the probes of the vg benchmark build (vg/src/bench_probe.hpp):
// the time inside the DP fill and inside the traceback of a kernel, in TSC ticks, and the number
// of graph positions at which the kernel filled a DP column. One thread only: plain counters.
// dozeu and GSSW are marked at the calls the vg probes mark (harness.cpp); the other kernels are
// marked inside their sources (the kcmp branch of each library in kcmp/).
#ifndef KCMP_PROBE_H_INCLUDED
#define KCMP_PROBE_H_INCLUDED

#include <stdint.h>
#include <x86intrin.h>

#ifdef __cplusplus
extern "C" {
#endif
extern uint64_t kcmp_fill_ticks, kcmp_trace_ticks, kcmp_columns, kcmp_probe_t0;
#ifdef __cplusplus
}
#endif

#define KCMP_FILL_BEGIN()  (kcmp_probe_t0 = __rdtsc())
#define KCMP_FILL_END()    (kcmp_fill_ticks += __rdtsc() - kcmp_probe_t0)
#define KCMP_TRACE_BEGIN() (kcmp_probe_t0 = __rdtsc())
#define KCMP_TRACE_END()   (kcmp_trace_ticks += __rdtsc() - kcmp_probe_t0)

#endif
