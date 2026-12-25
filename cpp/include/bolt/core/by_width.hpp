// A function of loops over arrays that is made for eight single numbers at a time as well as for four; the machine it
// runs on picks. (No product is fused into a sum in either: element by element they give the same bits.)
#pragma once

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#define BOLT_BY_WIDTH __attribute__((target_clones("avx2", "default")))
#else
#define BOLT_BY_WIDTH
#endif
