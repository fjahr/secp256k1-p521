/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_10X53_REPR_H
#define SECP256K1_FIELD_10X53_REPR_H

#include <stdint.h>

/** This field implementation represents the value as 10 uint64_t limbs in base
 *  2^53. It is the code of field_5x52.h with more and wider limbs, for the
 *  field of secp521r1. */
typedef struct {
   /* A field element f represents the sum(i=0..9, f.n[i] << (i*53)) mod p,
    * where p is the field modulus, 2^521 - 1.
    *
    * The individual limbs f.n[i] can exceed 2^53; the field's magnitude roughly
    * corresponds to how much excess is allowed. The value
    * sum(i=0..9, f.n[i] << (i*53)) may exceed p, unless the field element is
    * normalized. */
    uint64_t n[10];
    /*
     * Magnitude m requires:
     *     n[i] <= 2 * m * (2^53 - 1) for i=0..8
     *     n[9] <= 2 * m * (2^44 - 1)
     *
     * Normalized requires:
     *     n[i] <= (2^53 - 1) for i=0..8
     *     sum(i=0..9, n[i] << (i*53)) < p
     *     (together these imply n[9] <= 2^44 - 1)
     */
    SECP256K1_FE_VERIFY_FIELDS
} secp256k1_fe;

/* Unpacks a constant given as 17 32-bit words into a overlapping multi-limbed FE element.
 * The top word holds 9 bits. */
#define SECP256K1_FE_CONST17_INNER(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) { \
    (d0) | (((uint64_t)(d1) & 0x1FFFFFUL) << 32), \
    ((uint64_t)(d1) >> 21) | (((uint64_t)(d2)) << 11) | (((uint64_t)(d3) & 0x3FFUL) << 43), \
    ((uint64_t)(d3) >> 10) | (((uint64_t)(d4) & 0x7FFFFFFFUL) << 22), \
    ((uint64_t)(d4) >> 31) | (((uint64_t)(d5)) << 1) | (((uint64_t)(d6) & 0xFFFFFUL) << 33), \
    ((uint64_t)(d6) >> 20) | (((uint64_t)(d7)) << 12) | (((uint64_t)(d8) & 0x1FFUL) << 44), \
    ((uint64_t)(d8) >> 9) | (((uint64_t)(d9) & 0x3FFFFFFFUL) << 23), \
    ((uint64_t)(d9) >> 30) | (((uint64_t)(d10)) << 2) | (((uint64_t)(d11) & 0x7FFFFUL) << 34), \
    ((uint64_t)(d11) >> 19) | (((uint64_t)(d12)) << 13) | (((uint64_t)(d13) & 0xFFUL) << 45), \
    ((uint64_t)(d13) >> 8) | (((uint64_t)(d14) & 0x1FFFFFFFUL) << 24), \
    ((uint64_t)(d14) >> 29) | (((uint64_t)(d15)) << 3) | (((uint64_t)(d16) & 0x1FFUL) << 35) \
}

/* The same for a constant below 2^256, given as 8 32-bit words. */
#define SECP256K1_FE_CONST_INNER(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_CONST17_INNER(0, 0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

typedef struct {
    uint64_t n[9];
} secp256k1_fe_storage;

#define SECP256K1_FE_STORAGE_CONST17(d16, d15, d14, d13, d12, d11, d10, d9, d8, d7, d6, d5, d4, d3, d2, d1, d0) {{ \
    (d0) | (((uint64_t)(d1)) << 32), \
    (d2) | (((uint64_t)(d3)) << 32), \
    (d4) | (((uint64_t)(d5)) << 32), \
    (d6) | (((uint64_t)(d7)) << 32), \
    (d8) | (((uint64_t)(d9)) << 32), \
    (d10) | (((uint64_t)(d11)) << 32), \
    (d12) | (((uint64_t)(d13)) << 32), \
    (d14) | (((uint64_t)(d15)) << 32), \
    (d16) \
}}

#define SECP256K1_FE_STORAGE_CONST(d7, d6, d5, d4, d3, d2, d1, d0) \
    SECP256K1_FE_STORAGE_CONST17(0, 0, 0, 0, 0, 0, 0, 0, 0, (d7), (d6), (d5), (d4), (d3), (d2), (d1), (d0))

#define SECP256K1_FE_STORAGE_CONST_GET(d) \
    (uint32_t)d.n[8], \
    (uint32_t)(d.n[7] >> 32), (uint32_t)d.n[7], \
    (uint32_t)(d.n[6] >> 32), (uint32_t)d.n[6], \
    (uint32_t)(d.n[5] >> 32), (uint32_t)d.n[5], \
    (uint32_t)(d.n[4] >> 32), (uint32_t)d.n[4], \
    (uint32_t)(d.n[3] >> 32), (uint32_t)d.n[3], \
    (uint32_t)(d.n[2] >> 32), (uint32_t)d.n[2], \
    (uint32_t)(d.n[1] >> 32), (uint32_t)d.n[1], \
    (uint32_t)(d.n[0] >> 32), (uint32_t)d.n[0]

#endif /* SECP256K1_FIELD_10X53_REPR_H */
