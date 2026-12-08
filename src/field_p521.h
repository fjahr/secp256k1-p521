/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_P521_H
#define SECP256K1_FIELD_P521_H

/* This file holds the macros for field constants and the field constants for
 * the prime p = 2^521 - 1. It is included by field.h in place of the
 * definitions for secp256k1. */

#ifdef VERIFY
/* Magnitude and normalized value for constants. */
#define SECP256K1_FE_VERIFY_CONST17(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) \
    /* Magnitude is 0 for constant 0; 1 otherwise. */ \
    , (((d16) | (d15) | (d14) | (d13) | (d12) | (d11) | (d10) | (d9) | (d8) | (d7) | (d6) | (d5) | (d4) | (d3) | (d2) | (d1) | (d0)) != 0) \
    /* Normalized is 1 unless sum(d_i<<(32*i) for i=0..16) exceeds field modulus. */ \
    , (!((d16) > 0x1fful || ((d16) == 0x1fful && ((d15) & (d14) & (d13) & (d12) & (d11) & (d10) & (d9) & (d8) & (d7) & (d6) & (d5) & (d4) & (d3) & (d2) & (d1) & (d0)) == 0xfffffffful)))
#else
#define SECP256K1_FE_VERIFY_CONST17(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0)
#endif

/** This expands to an initializer for a secp256k1_fe valued sum((i*32) * d_i, i=0..16) mod p.
 *
 * d16 holds the top 9 bits and has to be below 2^9.
 *
 * It has magnitude 1, unless d_i are all 0, in which case the magnitude is 0.
 * It is normalized, unless sum(2^(i*32) * d_i, i=0..16) >= p.
 *
 * SECP256K1_FE_CONST17_INNER is provided by the implementation.
 */
#define SECP256K1_FE_CONST17(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {SECP256K1_FE_CONST17_INNER((d16), (d15), (d14), (d13), (d12), (d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) SECP256K1_FE_VERIFY_CONST17((d16), (d15), (d14), (d13), (d12), (d11), (d10), (d9), (d8), (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0)) }

/** The same for a value below 2^256, given as 8 words. */
#define SECP256K1_FE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) SECP256K1_FE_CONST17(0, 0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

static const secp256k1_fe secp256k1_fe_one = SECP256K1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 1);

#endif /* SECP256K1_FIELD_P521_H */
