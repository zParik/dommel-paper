#pragma once
// DOMMEL_SIMD_CLONES: a function compiled twice, for AVX2 and for the
// baseline x86-64 ISA, with the processor's path chosen once at load time
// (GCC and Clang target_clones, an ELF ifunc). For the loops it marks, the
// two paths give the same bits: every operation is an elementwise IEEE
// multiply, add, subtract or divide in the source's order, -ffp-contract=off
// keeps a multiply-add from fusing, and the "avx2" target does not enable
// FMA. The wider path only does four of them per instruction instead of
// two. Measured on the damper certificate's blocked solve (WECC 240-bus
// preparation): 48.9 s to 32.0 s on one
// thread, the waveform and every certificate reading identical.
//
// Empty where target_clones is unavailable (MSVC, non-ELF targets, other
// architectures): the baseline path alone, the same bits.
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__) && defined(__ELF__)
#define DOMMEL_SIMD_CLONES __attribute__((target_clones("avx2", "default")))
#else
#define DOMMEL_SIMD_CLONES
#endif
