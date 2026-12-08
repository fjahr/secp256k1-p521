/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_SCALAR_9X64_REPR_IMPL_H
#define SECP256K1_SCALAR_9X64_REPR_IMPL_H

#include "checkmem.h"
#include "int128.h"
#include "modinv64_9x62_impl.h"
#include "util.h"

/* Limbs of the order of secp521r1. The top limb has 9 bits. */
#define SECP256K1_N_0 ((uint64_t)0xBB6FB71E91386409ULL)
#define SECP256K1_N_1 ((uint64_t)0x3BB5C9B8899C47AEULL)
#define SECP256K1_N_2 ((uint64_t)0x7FCC0148F709A5D0ULL)
#define SECP256K1_N_3 ((uint64_t)0x51868783BF2F966BULL)
#define SECP256K1_N_4 ((uint64_t)0xFFFFFFFFFFFFFFFAULL)
#define SECP256K1_N_5 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_6 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_7 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_8 ((uint64_t)0x00000000000001FFULL)

/* Limbs of 2^521 minus the order. */
#define SECP256K1_N_C_0 (~SECP256K1_N_0 + 1)
#define SECP256K1_N_C_1 (~SECP256K1_N_1)
#define SECP256K1_N_C_2 (~SECP256K1_N_2)
#define SECP256K1_N_C_3 (~SECP256K1_N_3)
#define SECP256K1_N_C_4 (~SECP256K1_N_4)

/* Limbs of half the order. */
#define SECP256K1_N_H_0 ((uint64_t)0x5DB7DB8F489C3204ULL)
#define SECP256K1_N_H_1 ((uint64_t)0x1DDAE4DC44CE23D7ULL)
#define SECP256K1_N_H_2 ((uint64_t)0xBFE600A47B84D2E8ULL)
#define SECP256K1_N_H_3 ((uint64_t)0x28C343C1DF97CB35ULL)
#define SECP256K1_N_H_4 ((uint64_t)0xFFFFFFFFFFFFFFFDULL)
#define SECP256K1_N_H_5 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_H_6 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_H_7 ((uint64_t)0xFFFFFFFFFFFFFFFFULL)
#define SECP256K1_N_H_8 ((uint64_t)0x00000000000000FFULL)

SECP256K1_INLINE static void secp256k1_scalar_set_int(secp256k1_scalar *r, unsigned int v) {
    r->d[0] = v;
    r->d[1] = 0;
    r->d[2] = 0;
    r->d[3] = 0;
    r->d[4] = 0;
    r->d[5] = 0;
    r->d[6] = 0;
    r->d[7] = 0;
    r->d[8] = 0;

    SECP256K1_SCALAR_VERIFY(r);
}

SECP256K1_INLINE static uint32_t secp256k1_scalar_get_bits_limb32(const secp256k1_scalar *a, unsigned int offset, unsigned int count) {
    SECP256K1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);
    VERIFY_CHECK((offset + count - 1) >> 5 == offset >> 5);

    return (a->d[offset >> 6] >> (offset & 0x3F)) & (0xFFFFFFFF >> (32 - count));
}

SECP256K1_INLINE static uint32_t secp256k1_scalar_get_bits_var(const secp256k1_scalar *a, unsigned int offset, unsigned int count) {
    SECP256K1_SCALAR_VERIFY(a);
    VERIFY_CHECK(count > 0 && count <= 32);
    VERIFY_CHECK(offset <= 576 - count);

    if ((offset + count - 1) >> 6 == offset >> 6) {
        return (a->d[offset >> 6] >> (offset & 0x3F)) & (0xFFFFFFFF >> (32 - count));
    } else {
        VERIFY_CHECK((offset >> 6) + 1 < 9);
        VERIFY_CHECK((offset & 0x3F) > 0);
        return ((a->d[offset >> 6] >> (offset & 0x3F)) | (a->d[(offset >> 6) + 1] << (64 - (offset & 0x3F)))) & (0xFFFFFFFF >> (32 - count));
    }
}

SECP256K1_INLINE static int secp256k1_scalar_check_overflow(const secp256k1_scalar *a) {
    int yes = 0;
    int no = 0;
    /* The top limb of the order has 9 bits, so the top limb of a can be larger. */
    no |= (a->d[8] < SECP256K1_N_8);
    yes |= (a->d[8] > SECP256K1_N_8) & ~no;
    no |= (a->d[7] < SECP256K1_N_7) & ~yes; /* No need for a > check. */
    no |= (a->d[6] < SECP256K1_N_6) & ~yes; /* No need for a > check. */
    no |= (a->d[5] < SECP256K1_N_5) & ~yes; /* No need for a > check. */
    no |= (a->d[4] < SECP256K1_N_4) & ~yes;
    yes |= (a->d[4] > SECP256K1_N_4) & ~no;
    no |= (a->d[3] < SECP256K1_N_3) & ~yes;
    yes |= (a->d[3] > SECP256K1_N_3) & ~no;
    no |= (a->d[2] < SECP256K1_N_2) & ~yes;
    yes |= (a->d[2] > SECP256K1_N_2) & ~no;
    no |= (a->d[1] < SECP256K1_N_1) & ~yes;
    yes |= (a->d[1] > SECP256K1_N_1) & ~no;
    yes |= (a->d[0] >= SECP256K1_N_0) & ~no;
    return yes;
}

SECP256K1_INLINE static int secp256k1_scalar_reduce(secp256k1_scalar *r, unsigned int overflow) {
    secp256k1_uint128 t;
    VERIFY_CHECK(overflow <= 1);

    /* Subtracting the order is adding 2^521 minus the order and subtracting 2^521. */
    secp256k1_u128_from_u64(&t, r->d[0]);
    secp256k1_u128_accum_u64(&t, overflow * SECP256K1_N_C_0);
    r->d[0] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[1]);
    secp256k1_u128_accum_u64(&t, overflow * SECP256K1_N_C_1);
    r->d[1] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[2]);
    secp256k1_u128_accum_u64(&t, overflow * SECP256K1_N_C_2);
    r->d[2] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[3]);
    secp256k1_u128_accum_u64(&t, overflow * SECP256K1_N_C_3);
    r->d[3] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[4]);
    secp256k1_u128_accum_u64(&t, overflow * SECP256K1_N_C_4);
    r->d[4] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[5]);
    r->d[5] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[6]);
    r->d[6] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[7]);
    r->d[7] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[8]);
    r->d[8] = secp256k1_u128_to_u64(&t) - ((uint64_t)overflow << 9);

    SECP256K1_SCALAR_VERIFY(r);
    return overflow;
}

static int secp256k1_scalar_add(secp256k1_scalar *r, const secp256k1_scalar *a, const secp256k1_scalar *b) {
    int overflow;
    secp256k1_uint128 t;
    SECP256K1_SCALAR_VERIFY(a);
    SECP256K1_SCALAR_VERIFY(b);

    secp256k1_u128_from_u64(&t, a->d[0]);
    secp256k1_u128_accum_u64(&t, b->d[0]);
    r->d[0] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[1]);
    secp256k1_u128_accum_u64(&t, b->d[1]);
    r->d[1] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[2]);
    secp256k1_u128_accum_u64(&t, b->d[2]);
    r->d[2] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[3]);
    secp256k1_u128_accum_u64(&t, b->d[3]);
    r->d[3] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[4]);
    secp256k1_u128_accum_u64(&t, b->d[4]);
    r->d[4] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[5]);
    secp256k1_u128_accum_u64(&t, b->d[5]);
    r->d[5] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[6]);
    secp256k1_u128_accum_u64(&t, b->d[6]);
    r->d[6] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[7]);
    secp256k1_u128_accum_u64(&t, b->d[7]);
    r->d[7] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, a->d[8]);
    secp256k1_u128_accum_u64(&t, b->d[8]);
    r->d[8] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    overflow = secp256k1_u128_to_u64(&t) + secp256k1_scalar_check_overflow(r);
    VERIFY_CHECK(overflow == 0 || overflow == 1);
    secp256k1_scalar_reduce(r, overflow);

    SECP256K1_SCALAR_VERIFY(r);
    return overflow;
}

static void secp256k1_scalar_cadd_bit(secp256k1_scalar *r, unsigned int bit, int flag) {
    secp256k1_uint128 t;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_SCALAR_VERIFY(r);
    VERIFY_CHECK(bit < 521);

    bit += ((uint32_t) vflag - 1) & 0x400;  /* forcing (bit >> 6) > 8 makes this a noop */
    secp256k1_u128_from_u64(&t, r->d[0]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 0)) << (bit & 0x3F));
    r->d[0] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[1]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 1)) << (bit & 0x3F));
    r->d[1] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[2]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 2)) << (bit & 0x3F));
    r->d[2] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[3]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 3)) << (bit & 0x3F));
    r->d[3] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[4]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 4)) << (bit & 0x3F));
    r->d[4] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[5]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 5)) << (bit & 0x3F));
    r->d[5] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[6]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 6)) << (bit & 0x3F));
    r->d[6] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[7]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 7)) << (bit & 0x3F));
    r->d[7] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[8]);
    secp256k1_u128_accum_u64(&t, ((uint64_t)((bit >> 6) == 8)) << (bit & 0x3F));
    r->d[8] = secp256k1_u128_to_u64(&t);

    SECP256K1_SCALAR_VERIFY(r);
    VERIFY_CHECK(secp256k1_u128_hi_u64(&t) == 0);
}

static void secp256k1_scalar_set_b32(secp256k1_scalar *r, const unsigned char *b32, int *overflow) {
    int over;
    uint64_t hi;
    secp256k1_uint128 t;
    r->d[0] = secp256k1_read_be64(&b32[58]);
    r->d[1] = secp256k1_read_be64(&b32[50]);
    r->d[2] = secp256k1_read_be64(&b32[42]);
    r->d[3] = secp256k1_read_be64(&b32[34]);
    r->d[4] = secp256k1_read_be64(&b32[26]);
    r->d[5] = secp256k1_read_be64(&b32[18]);
    r->d[6] = secp256k1_read_be64(&b32[10]);
    r->d[7] = secp256k1_read_be64(&b32[2]);
    r->d[8] = ((uint64_t)b32[0] << 8) | b32[1];

    /* The 66 bytes hold 528 bits. The 7 bits from bit 521 on are folded in first:
     * hi * 2^521 = hi * (2^521 - n) (mod n). The result is below 2^521 + 2^266,
     * which is less than 2n. */
    hi = r->d[8] >> 9;
    r->d[8] &= 0x1FF;
    secp256k1_u128_from_u64(&t, r->d[0]);
    secp256k1_u128_accum_mul(&t, hi, SECP256K1_N_C_0);
    r->d[0] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[1]);
    secp256k1_u128_accum_mul(&t, hi, SECP256K1_N_C_1);
    r->d[1] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[2]);
    secp256k1_u128_accum_mul(&t, hi, SECP256K1_N_C_2);
    r->d[2] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[3]);
    secp256k1_u128_accum_mul(&t, hi, SECP256K1_N_C_3);
    r->d[3] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[4]);
    secp256k1_u128_accum_mul(&t, hi, SECP256K1_N_C_4);
    r->d[4] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[5]);
    r->d[5] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[6]);
    r->d[6] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[7]);
    r->d[7] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[8]);
    r->d[8] = secp256k1_u128_to_u64(&t);

    over = secp256k1_scalar_reduce(r, secp256k1_scalar_check_overflow(r)) | (hi != 0);
    if (overflow) {
        *overflow = over;
    }

    SECP256K1_SCALAR_VERIFY(r);
}

static void secp256k1_scalar_get_b32(unsigned char *bin, const secp256k1_scalar* a) {
    SECP256K1_SCALAR_VERIFY(a);

    /* The first two bytes hold bits 512 to 520. */
    bin[0] = (a->d[8] >> 8) & 0xFF;
    bin[1] = a->d[8] & 0xFF;
    secp256k1_write_be64(&bin[2],  a->d[7]);
    secp256k1_write_be64(&bin[10], a->d[6]);
    secp256k1_write_be64(&bin[18], a->d[5]);
    secp256k1_write_be64(&bin[26], a->d[4]);
    secp256k1_write_be64(&bin[34], a->d[3]);
    secp256k1_write_be64(&bin[42], a->d[2]);
    secp256k1_write_be64(&bin[50], a->d[1]);
    secp256k1_write_be64(&bin[58], a->d[0]);
}

SECP256K1_INLINE static int secp256k1_scalar_is_zero(const secp256k1_scalar *a) {
    SECP256K1_SCALAR_VERIFY(a);

    return (a->d[0] | a->d[1] | a->d[2] | a->d[3] | a->d[4] | a->d[5] | a->d[6] | a->d[7] | a->d[8]) == 0;
}

static void secp256k1_scalar_negate(secp256k1_scalar *r, const secp256k1_scalar *a) {
    uint64_t nonzero = 0xFFFFFFFFFFFFFFFFULL * (secp256k1_scalar_is_zero(a) == 0);
    secp256k1_uint128 t;
    SECP256K1_SCALAR_VERIFY(a);

    secp256k1_u128_from_u64(&t, ~a->d[0]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_0 + 1);
    r->d[0] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[1]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_1);
    r->d[1] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[2]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_2);
    r->d[2] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[3]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_3);
    r->d[3] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[4]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_4);
    r->d[4] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[5]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_5);
    r->d[5] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[6]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_6);
    r->d[6] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[7]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_7);
    r->d[7] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, ~a->d[8]);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_8);
    r->d[8] = secp256k1_u128_to_u64(&t) & nonzero;

    SECP256K1_SCALAR_VERIFY(r);
}

static void secp256k1_scalar_half(secp256k1_scalar *r, const secp256k1_scalar *a) {
    /* Writing `/` for field division and `//` for integer division, we compute
     *
     *   a/2 = (a - (a&1))/2 + (a&1)/2
     *       = (a >> 1) + (a&1 ?    1/2 : 0)
     *       = (a >> 1) + (a&1 ? n//2+1 : 0),
     *
     * where n is the group order and in the last equality we have used 1/2 = n//2+1 (mod n).
     * For n//2, we have the constants SECP256K1_N_H_0, ...
     *
     * This sum does not overflow. The most extreme case is a = -2, the largest odd scalar. Here:
     * - the left summand is:  a >> 1 = (a - a&1)/2 = (n-2-1)//2           = (n-3)//2
     * - the right summand is: a&1 ? n//2+1 : 0 = n//2+1 = (n-1)//2 + 2//2 = (n+1)//2
     * Together they sum to (n-3)//2 + (n+1)//2 = (2n-2)//2 = n - 1, which is less than n.
     */
    uint64_t mask = -(uint64_t)(a->d[0] & 1U);
    secp256k1_uint128 t;
    SECP256K1_SCALAR_VERIFY(a);

    secp256k1_u128_from_u64(&t, (a->d[0] >> 1) | (a->d[1] << 63));
    secp256k1_u128_accum_u64(&t, (SECP256K1_N_H_0 + 1U) & mask);
    r->d[0] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[1] >> 1) | (a->d[2] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_1 & mask);
    r->d[1] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[2] >> 1) | (a->d[3] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_2 & mask);
    r->d[2] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[3] >> 1) | (a->d[4] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_3 & mask);
    r->d[3] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[4] >> 1) | (a->d[5] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_4 & mask);
    r->d[4] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[5] >> 1) | (a->d[6] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_5 & mask);
    r->d[5] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[6] >> 1) | (a->d[7] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_6 & mask);
    r->d[6] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, (a->d[7] >> 1) | (a->d[8] << 63));
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_7 & mask);
    r->d[7] = secp256k1_u128_to_u64(&t); secp256k1_u128_rshift(&t, 64);
    r->d[8] = secp256k1_u128_to_u64(&t) + (a->d[8] >> 1) + (SECP256K1_N_H_8 & mask);
#ifdef VERIFY
    /* The line above only computed the bottom 64 bits of r->d[8]; redo the computation
     * in full 128 bits to make sure the top 64 bits are indeed zero. */
    secp256k1_u128_accum_u64(&t, a->d[8] >> 1);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_H_8 & mask);
    secp256k1_u128_rshift(&t, 64);
    VERIFY_CHECK(secp256k1_u128_to_u64(&t) == 0);

    SECP256K1_SCALAR_VERIFY(r);
#endif
}

SECP256K1_INLINE static int secp256k1_scalar_is_one(const secp256k1_scalar *a) {
    SECP256K1_SCALAR_VERIFY(a);

    return ((a->d[0] ^ 1) | a->d[1] | a->d[2] | a->d[3] | a->d[4] | a->d[5] | a->d[6] | a->d[7] | a->d[8]) == 0;
}

static int secp256k1_scalar_is_high(const secp256k1_scalar *a) {
    int yes = 0;
    int no = 0;
    SECP256K1_SCALAR_VERIFY(a);

    no |= (a->d[8] < SECP256K1_N_H_8);
    yes |= (a->d[8] > SECP256K1_N_H_8) & ~no;
    no |= (a->d[7] < SECP256K1_N_H_7) & ~yes; /* No need for a > check. */
    no |= (a->d[6] < SECP256K1_N_H_6) & ~yes; /* No need for a > check. */
    no |= (a->d[5] < SECP256K1_N_H_5) & ~yes; /* No need for a > check. */
    no |= (a->d[4] < SECP256K1_N_H_4) & ~yes;
    yes |= (a->d[4] > SECP256K1_N_H_4) & ~no;
    no |= (a->d[3] < SECP256K1_N_H_3) & ~yes;
    yes |= (a->d[3] > SECP256K1_N_H_3) & ~no;
    no |= (a->d[2] < SECP256K1_N_H_2) & ~yes;
    yes |= (a->d[2] > SECP256K1_N_H_2) & ~no;
    no |= (a->d[1] < SECP256K1_N_H_1) & ~yes;
    yes |= (a->d[1] > SECP256K1_N_H_1) & ~no;
    yes |= (a->d[0] > SECP256K1_N_H_0) & ~no;
    return yes;
}

static int secp256k1_scalar_cond_negate(secp256k1_scalar *r, int flag) {
    /* If we are flag = 0, mask = 00...00 and this is a no-op;
     * if we are flag = 1, mask = 11...11 and this is identical to secp256k1_scalar_negate */
    volatile int vflag = flag;
    uint64_t mask = -vflag;
    uint64_t nonzero = (secp256k1_scalar_is_zero(r) != 0) - 1;
    secp256k1_uint128 t;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_SCALAR_VERIFY(r);

    secp256k1_u128_from_u64(&t, r->d[0] ^ mask);
    secp256k1_u128_accum_u64(&t, (SECP256K1_N_0 + 1) & mask);
    r->d[0] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[1] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_1 & mask);
    r->d[1] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[2] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_2 & mask);
    r->d[2] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[3] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_3 & mask);
    r->d[3] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[4] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_4 & mask);
    r->d[4] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[5] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_5 & mask);
    r->d[5] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[6] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_6 & mask);
    r->d[6] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[7] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_7 & mask);
    r->d[7] = secp256k1_u128_to_u64(&t) & nonzero; secp256k1_u128_rshift(&t, 64);
    secp256k1_u128_accum_u64(&t, r->d[8] ^ mask);
    secp256k1_u128_accum_u64(&t, SECP256K1_N_8 & mask);
    r->d[8] = secp256k1_u128_to_u64(&t) & nonzero;

    SECP256K1_SCALAR_VERIFY(r);
    return 2 * (mask == 0) - 1;
}

/* Inspired by the macros in OpenSSL's crypto/bn/asm/x86_64-gcc.c. */

/** Add a*b to the number defined by (c0,c1,c2). c2 must never overflow. */
#define muladd(a,b) { \
    uint64_t tl, th; \
    { \
        secp256k1_uint128 t; \
        secp256k1_u128_mul(&t, a, b); \
        th = secp256k1_u128_hi_u64(&t);  /* at most 0xFFFFFFFFFFFFFFFE */ \
        tl = secp256k1_u128_to_u64(&t); \
    } \
    c0 += tl;                 /* overflow is handled on the next line */ \
    th += (c0 < tl);          /* at most 0xFFFFFFFFFFFFFFFF */ \
    c1 += th;                 /* overflow is handled on the next line */ \
    c2 += (c1 < th);          /* never overflows by contract (verified in the next line) */ \
    VERIFY_CHECK((c1 >= th) || (c2 != 0)); \
}

/** Add a*b to the number defined by (c0,c1). c1 must never overflow. */
#define muladd_fast(a,b) { \
    uint64_t tl, th; \
    { \
        secp256k1_uint128 t; \
        secp256k1_u128_mul(&t, a, b); \
        th = secp256k1_u128_hi_u64(&t);  /* at most 0xFFFFFFFFFFFFFFFE */ \
        tl = secp256k1_u128_to_u64(&t); \
    } \
    c0 += tl;                 /* overflow is handled on the next line */ \
    th += (c0 < tl);          /* at most 0xFFFFFFFFFFFFFFFF */ \
    c1 += th;                 /* never overflows by contract (verified in the next line) */ \
    VERIFY_CHECK(c1 >= th); \
}

/** Add a to the number defined by (c0,c1,c2). c2 must never overflow. */
#define sumadd(a) { \
    unsigned int over; \
    c0 += (a);                  /* overflow is handled on the next line */ \
    over = (c0 < (a));         \
    c1 += over;                 /* overflow is handled on the next line */ \
    c2 += (c1 < over);          /* never overflows by contract */ \
}

/** Add a to the number defined by (c0,c1). c1 must never overflow, c2 must be zero. */
#define sumadd_fast(a) { \
    c0 += (a);                 /* overflow is handled on the next line */ \
    c1 += (c0 < (a));          /* never overflows by contract (verified the next line) */ \
    VERIFY_CHECK((c1 != 0) | (c0 >= (a))); \
    VERIFY_CHECK(c2 == 0); \
}

/** Extract the lowest 64 bits of (c0,c1,c2) into n, and left shift the number 64 bits. */
#define extract(n) { \
    (n) = c0; \
    c0 = c1; \
    c1 = c2; \
    c2 = 0; \
}

/** Extract the lowest 64 bits of (c0,c1,c2) into n, and left shift the number 64 bits. c2 is required to be zero. */
#define extract_fast(n) { \
    (n) = c0; \
    c0 = c1; \
    c1 = 0; \
    VERIFY_CHECK(c2 == 0); \
}

static void secp256k1_scalar_reduce_1152(secp256k1_scalar *r, const uint64_t *l) {
    uint64_t c0, c1, c2;
    /* n is the part of l from bit 521 on. */
    uint64_t n0 = (l[8] >> 9) | (l[9] << 55),
             n1 = (l[9] >> 9) | (l[10] << 55),
             n2 = (l[10] >> 9) | (l[11] << 55),
             n3 = (l[11] >> 9) | (l[12] << 55),
             n4 = (l[12] >> 9) | (l[13] << 55),
             n5 = (l[13] >> 9) | (l[14] << 55),
             n6 = (l[14] >> 9) | (l[15] << 55),
             n7 = (l[15] >> 9) | (l[16] << 55),
             n8 = (l[16] >> 9) | (l[17] << 55);
    uint64_t m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12;
    uint64_t q0, q1, q2, q3, q4;
    uint64_t p0, p1, p2, p3, p4, p5, p6, p7, p8;

    /* The input is the product of two scalars, which is below 2^1042. */
    VERIFY_CHECK(l[17] == 0);
    VERIFY_CHECK(l[16] >> 18 == 0);

    /* Reduce 1042 bits into 781. */
    /* m[0..12] = l[bits 0..520] + n[0..8] * SECP256K1_N_C. */
    c0 = l[0]; c1 = 0; c2 = 0;
    muladd(n0, SECP256K1_N_C_0);
    extract(m0);
    sumadd(l[1]);
    muladd(n1, SECP256K1_N_C_0);
    muladd(n0, SECP256K1_N_C_1);
    extract(m1);
    sumadd(l[2]);
    muladd(n2, SECP256K1_N_C_0);
    muladd(n1, SECP256K1_N_C_1);
    muladd(n0, SECP256K1_N_C_2);
    extract(m2);
    sumadd(l[3]);
    muladd(n3, SECP256K1_N_C_0);
    muladd(n2, SECP256K1_N_C_1);
    muladd(n1, SECP256K1_N_C_2);
    muladd(n0, SECP256K1_N_C_3);
    extract(m3);
    sumadd(l[4]);
    muladd(n4, SECP256K1_N_C_0);
    muladd(n3, SECP256K1_N_C_1);
    muladd(n2, SECP256K1_N_C_2);
    muladd(n1, SECP256K1_N_C_3);
    muladd(n0, SECP256K1_N_C_4);
    extract(m4);
    sumadd(l[5]);
    muladd(n5, SECP256K1_N_C_0);
    muladd(n4, SECP256K1_N_C_1);
    muladd(n3, SECP256K1_N_C_2);
    muladd(n2, SECP256K1_N_C_3);
    muladd(n1, SECP256K1_N_C_4);
    extract(m5);
    sumadd(l[6]);
    muladd(n6, SECP256K1_N_C_0);
    muladd(n5, SECP256K1_N_C_1);
    muladd(n4, SECP256K1_N_C_2);
    muladd(n3, SECP256K1_N_C_3);
    muladd(n2, SECP256K1_N_C_4);
    extract(m6);
    sumadd(l[7]);
    muladd(n7, SECP256K1_N_C_0);
    muladd(n6, SECP256K1_N_C_1);
    muladd(n5, SECP256K1_N_C_2);
    muladd(n4, SECP256K1_N_C_3);
    muladd(n3, SECP256K1_N_C_4);
    extract(m7);
    sumadd(l[8] & 0x1FF);
    muladd(n8, SECP256K1_N_C_0);
    muladd(n7, SECP256K1_N_C_1);
    muladd(n6, SECP256K1_N_C_2);
    muladd(n5, SECP256K1_N_C_3);
    muladd(n4, SECP256K1_N_C_4);
    extract(m8);
    muladd(n8, SECP256K1_N_C_1);
    muladd(n7, SECP256K1_N_C_2);
    muladd(n6, SECP256K1_N_C_3);
    muladd(n5, SECP256K1_N_C_4);
    extract(m9);
    muladd(n8, SECP256K1_N_C_2);
    muladd(n7, SECP256K1_N_C_3);
    muladd(n6, SECP256K1_N_C_4);
    extract(m10);
    muladd(n8, SECP256K1_N_C_3);
    muladd(n7, SECP256K1_N_C_4);
    extract(m11);
    muladd(n8, SECP256K1_N_C_4);
    extract(m12);
    VERIFY_CHECK(c0 == 0);
    VERIFY_CHECK(m12 >> 13 == 0);

    /* Reduce 781 bits into 522. */
    /* p[0..8] = m[bits 0..520] + q[0..4] * SECP256K1_N_C, where q is the part of m from bit 521 on. */
    q0 = (m8 >> 9) | (m9 << 55);
    q1 = (m9 >> 9) | (m10 << 55);
    q2 = (m10 >> 9) | (m11 << 55);
    q3 = (m11 >> 9) | (m12 << 55);
    q4 = m12 >> 9;
    c0 = m0; c1 = 0; c2 = 0;
    muladd(q0, SECP256K1_N_C_0);
    extract(p0);
    sumadd(m1);
    muladd(q1, SECP256K1_N_C_0);
    muladd(q0, SECP256K1_N_C_1);
    extract(p1);
    sumadd(m2);
    muladd(q2, SECP256K1_N_C_0);
    muladd(q1, SECP256K1_N_C_1);
    muladd(q0, SECP256K1_N_C_2);
    extract(p2);
    sumadd(m3);
    muladd(q3, SECP256K1_N_C_0);
    muladd(q2, SECP256K1_N_C_1);
    muladd(q1, SECP256K1_N_C_2);
    muladd(q0, SECP256K1_N_C_3);
    extract(p3);
    sumadd(m4);
    muladd(q4, SECP256K1_N_C_0);
    muladd(q3, SECP256K1_N_C_1);
    muladd(q2, SECP256K1_N_C_2);
    muladd(q1, SECP256K1_N_C_3);
    muladd(q0, SECP256K1_N_C_4);
    extract(p4);
    sumadd(m5);
    muladd(q4, SECP256K1_N_C_1);
    muladd(q3, SECP256K1_N_C_2);
    muladd(q2, SECP256K1_N_C_3);
    muladd(q1, SECP256K1_N_C_4);
    extract(p5);
    sumadd(m6);
    muladd(q4, SECP256K1_N_C_2);
    muladd(q3, SECP256K1_N_C_3);
    muladd(q2, SECP256K1_N_C_4);
    extract(p6);
    sumadd(m7);
    muladd(q4, SECP256K1_N_C_3);
    muladd(q3, SECP256K1_N_C_4);
    extract(p7);
    sumadd(m8 & 0x1FF);
    muladd(q4, SECP256K1_N_C_4);
    extract(p8);
    VERIFY_CHECK(c0 == 0);
    VERIFY_CHECK(p8 >> 10 == 0);

    /* The result is below 2^521 + 2^519, so one subtraction of the order is enough. */
    r->d[0] = p0;
    r->d[1] = p1;
    r->d[2] = p2;
    r->d[3] = p3;
    r->d[4] = p4;
    r->d[5] = p5;
    r->d[6] = p6;
    r->d[7] = p7;
    r->d[8] = p8;
    secp256k1_scalar_reduce(r, secp256k1_scalar_check_overflow(r));
}

static void secp256k1_scalar_mul_1152(uint64_t *l18, const secp256k1_scalar *a, const secp256k1_scalar *b) {
    /* 160 bit accumulator. */
    uint64_t c0 = 0, c1 = 0;
    uint32_t c2 = 0;

    /* l18[0..17] = a[0..8] * b[0..8]. */
    muladd_fast(a->d[0], b->d[0]);
    extract_fast(l18[0]);
    muladd(a->d[0], b->d[1]);
    muladd(a->d[1], b->d[0]);
    extract(l18[1]);
    muladd(a->d[0], b->d[2]);
    muladd(a->d[1], b->d[1]);
    muladd(a->d[2], b->d[0]);
    extract(l18[2]);
    muladd(a->d[0], b->d[3]);
    muladd(a->d[1], b->d[2]);
    muladd(a->d[2], b->d[1]);
    muladd(a->d[3], b->d[0]);
    extract(l18[3]);
    muladd(a->d[0], b->d[4]);
    muladd(a->d[1], b->d[3]);
    muladd(a->d[2], b->d[2]);
    muladd(a->d[3], b->d[1]);
    muladd(a->d[4], b->d[0]);
    extract(l18[4]);
    muladd(a->d[0], b->d[5]);
    muladd(a->d[1], b->d[4]);
    muladd(a->d[2], b->d[3]);
    muladd(a->d[3], b->d[2]);
    muladd(a->d[4], b->d[1]);
    muladd(a->d[5], b->d[0]);
    extract(l18[5]);
    muladd(a->d[0], b->d[6]);
    muladd(a->d[1], b->d[5]);
    muladd(a->d[2], b->d[4]);
    muladd(a->d[3], b->d[3]);
    muladd(a->d[4], b->d[2]);
    muladd(a->d[5], b->d[1]);
    muladd(a->d[6], b->d[0]);
    extract(l18[6]);
    muladd(a->d[0], b->d[7]);
    muladd(a->d[1], b->d[6]);
    muladd(a->d[2], b->d[5]);
    muladd(a->d[3], b->d[4]);
    muladd(a->d[4], b->d[3]);
    muladd(a->d[5], b->d[2]);
    muladd(a->d[6], b->d[1]);
    muladd(a->d[7], b->d[0]);
    extract(l18[7]);
    muladd(a->d[0], b->d[8]);
    muladd(a->d[1], b->d[7]);
    muladd(a->d[2], b->d[6]);
    muladd(a->d[3], b->d[5]);
    muladd(a->d[4], b->d[4]);
    muladd(a->d[5], b->d[3]);
    muladd(a->d[6], b->d[2]);
    muladd(a->d[7], b->d[1]);
    muladd(a->d[8], b->d[0]);
    extract(l18[8]);
    muladd(a->d[1], b->d[8]);
    muladd(a->d[2], b->d[7]);
    muladd(a->d[3], b->d[6]);
    muladd(a->d[4], b->d[5]);
    muladd(a->d[5], b->d[4]);
    muladd(a->d[6], b->d[3]);
    muladd(a->d[7], b->d[2]);
    muladd(a->d[8], b->d[1]);
    extract(l18[9]);
    muladd(a->d[2], b->d[8]);
    muladd(a->d[3], b->d[7]);
    muladd(a->d[4], b->d[6]);
    muladd(a->d[5], b->d[5]);
    muladd(a->d[6], b->d[4]);
    muladd(a->d[7], b->d[3]);
    muladd(a->d[8], b->d[2]);
    extract(l18[10]);
    muladd(a->d[3], b->d[8]);
    muladd(a->d[4], b->d[7]);
    muladd(a->d[5], b->d[6]);
    muladd(a->d[6], b->d[5]);
    muladd(a->d[7], b->d[4]);
    muladd(a->d[8], b->d[3]);
    extract(l18[11]);
    muladd(a->d[4], b->d[8]);
    muladd(a->d[5], b->d[7]);
    muladd(a->d[6], b->d[6]);
    muladd(a->d[7], b->d[5]);
    muladd(a->d[8], b->d[4]);
    extract(l18[12]);
    muladd(a->d[5], b->d[8]);
    muladd(a->d[6], b->d[7]);
    muladd(a->d[7], b->d[6]);
    muladd(a->d[8], b->d[5]);
    extract(l18[13]);
    muladd(a->d[6], b->d[8]);
    muladd(a->d[7], b->d[7]);
    muladd(a->d[8], b->d[6]);
    extract(l18[14]);
    muladd(a->d[7], b->d[8]);
    muladd(a->d[8], b->d[7]);
    extract(l18[15]);
    muladd_fast(a->d[8], b->d[8]);
    extract_fast(l18[16]);
    VERIFY_CHECK(c1 == 0);
    l18[17] = c0;
}

#undef sumadd
#undef sumadd_fast
#undef muladd
#undef muladd_fast
#undef extract
#undef extract_fast

static void secp256k1_scalar_mul(secp256k1_scalar *r, const secp256k1_scalar *a, const secp256k1_scalar *b) {
    uint64_t l[18];
    SECP256K1_SCALAR_VERIFY(a);
    SECP256K1_SCALAR_VERIFY(b);

    secp256k1_scalar_mul_1152(l, a, b);
    secp256k1_scalar_reduce_1152(r, l);

    SECP256K1_SCALAR_VERIFY(r);
}

static void secp256k1_scalar_split_128(secp256k1_scalar *r1, secp256k1_scalar *r2, const secp256k1_scalar *k) {
    SECP256K1_SCALAR_VERIFY(k);

    /* The cut is at bit 261, so that the two parts have 261 and 260 bits. */
    r1->d[0] = k->d[0];
    r1->d[1] = k->d[1];
    r1->d[2] = k->d[2];
    r1->d[3] = k->d[3];
    r1->d[4] = k->d[4] & 0x1F;
    r1->d[5] = 0;
    r1->d[6] = 0;
    r1->d[7] = 0;
    r1->d[8] = 0;
    r2->d[0] = (k->d[4] >> 5) | (k->d[5] << 59);
    r2->d[1] = (k->d[5] >> 5) | (k->d[6] << 59);
    r2->d[2] = (k->d[6] >> 5) | (k->d[7] << 59);
    r2->d[3] = (k->d[7] >> 5) | (k->d[8] << 59);
    r2->d[4] = k->d[8] >> 5;
    r2->d[5] = 0;
    r2->d[6] = 0;
    r2->d[7] = 0;
    r2->d[8] = 0;

    SECP256K1_SCALAR_VERIFY(r1);
    SECP256K1_SCALAR_VERIFY(r2);
}

SECP256K1_INLINE static int secp256k1_scalar_eq(const secp256k1_scalar *a, const secp256k1_scalar *b) {
    SECP256K1_SCALAR_VERIFY(a);
    SECP256K1_SCALAR_VERIFY(b);

    return ((a->d[0] ^ b->d[0]) | (a->d[1] ^ b->d[1]) | (a->d[2] ^ b->d[2]) | (a->d[3] ^ b->d[3]) | (a->d[4] ^ b->d[4])
          | (a->d[5] ^ b->d[5]) | (a->d[6] ^ b->d[6]) | (a->d[7] ^ b->d[7]) | (a->d[8] ^ b->d[8])) == 0;
}

SECP256K1_INLINE static void secp256k1_scalar_mul_shift_var(secp256k1_scalar *r, const secp256k1_scalar *a, const secp256k1_scalar *b, unsigned int shift) {
    uint64_t l[18];
    unsigned int shiftlimbs;
    unsigned int shiftlow;
    unsigned int shifthigh;
    SECP256K1_SCALAR_VERIFY(a);
    SECP256K1_SCALAR_VERIFY(b);
    VERIFY_CHECK(shift >= 521);

    secp256k1_scalar_mul_1152(l, a, b);
    shiftlimbs = shift >> 6;
    shiftlow = shift & 0x3F;
    shifthigh = 64 - shiftlow;
    r->d[0] = shift < 1152 ? (l[0 + shiftlimbs] >> shiftlow | (shift < 1088 && shiftlow ? (l[1 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[1] = shift < 1088 ? (l[1 + shiftlimbs] >> shiftlow | (shift < 1024 && shiftlow ? (l[2 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[2] = shift < 1024 ? (l[2 + shiftlimbs] >> shiftlow | (shift < 960 && shiftlow ? (l[3 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[3] = shift < 960 ? (l[3 + shiftlimbs] >> shiftlow | (shift < 896 && shiftlow ? (l[4 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[4] = shift < 896 ? (l[4 + shiftlimbs] >> shiftlow | (shift < 832 && shiftlow ? (l[5 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[5] = shift < 832 ? (l[5 + shiftlimbs] >> shiftlow | (shift < 768 && shiftlow ? (l[6 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[6] = shift < 768 ? (l[6 + shiftlimbs] >> shiftlow | (shift < 704 && shiftlow ? (l[7 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[7] = shift < 704 ? (l[7 + shiftlimbs] >> shiftlow | (shift < 640 && shiftlow ? (l[8 + shiftlimbs] << shifthigh) : 0)) : 0;
    r->d[8] = shift < 640 ? (l[8 + shiftlimbs] >> shiftlow | (shift < 576 && shiftlow ? (l[9 + shiftlimbs] << shifthigh) : 0)) : 0;
    secp256k1_scalar_cadd_bit(r, 0, (l[(shift - 1) >> 6] >> ((shift - 1) & 0x3f)) & 1);

    SECP256K1_SCALAR_VERIFY(r);
}

static SECP256K1_INLINE void secp256k1_scalar_cmov(secp256k1_scalar *r, const secp256k1_scalar *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_SCALAR_VERIFY(a);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->d, sizeof(r->d));

    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->d[0] = (r->d[0] & mask0) | (a->d[0] & mask1);
    r->d[1] = (r->d[1] & mask0) | (a->d[1] & mask1);
    r->d[2] = (r->d[2] & mask0) | (a->d[2] & mask1);
    r->d[3] = (r->d[3] & mask0) | (a->d[3] & mask1);
    r->d[4] = (r->d[4] & mask0) | (a->d[4] & mask1);
    r->d[5] = (r->d[5] & mask0) | (a->d[5] & mask1);
    r->d[6] = (r->d[6] & mask0) | (a->d[6] & mask1);
    r->d[7] = (r->d[7] & mask0) | (a->d[7] & mask1);
    r->d[8] = (r->d[8] & mask0) | (a->d[8] & mask1);

    SECP256K1_SCALAR_VERIFY(r);
}

static void secp256k1_scalar_from_signed62(secp256k1_scalar *r, const secp256k1_modinv64_signed62 *a) {
    const uint64_t a0 = a->v[0], a1 = a->v[1], a2 = a->v[2], a3 = a->v[3], a4 = a->v[4],
                   a5 = a->v[5], a6 = a->v[6], a7 = a->v[7], a8 = a->v[8];

    /* The output from secp256k1_modinv64{_var} should be normalized to range [0,modulus), and
     * have limbs in [0,2^62). The modulus is < 2^521, so the top limb must be below 2^(521-62*8).
     */
    VERIFY_CHECK(a0 >> 62 == 0);
    VERIFY_CHECK(a1 >> 62 == 0);
    VERIFY_CHECK(a2 >> 62 == 0);
    VERIFY_CHECK(a3 >> 62 == 0);
    VERIFY_CHECK(a4 >> 62 == 0);
    VERIFY_CHECK(a5 >> 62 == 0);
    VERIFY_CHECK(a6 >> 62 == 0);
    VERIFY_CHECK(a7 >> 62 == 0);
    VERIFY_CHECK(a8 >> 25 == 0);

    r->d[0] = a0       | a1 << 62;
    r->d[1] = a1 >>  2 | a2 << 60;
    r->d[2] = a2 >>  4 | a3 << 58;
    r->d[3] = a3 >>  6 | a4 << 56;
    r->d[4] = a4 >>  8 | a5 << 54;
    r->d[5] = a5 >> 10 | a6 << 52;
    r->d[6] = a6 >> 12 | a7 << 50;
    r->d[7] = a7 >> 14 | a8 << 48;
    r->d[8] = a8 >> 16;

    SECP256K1_SCALAR_VERIFY(r);
}

static void secp256k1_scalar_to_signed62(secp256k1_modinv64_signed62 *r, const secp256k1_scalar *a) {
    const uint64_t M62 = UINT64_MAX >> 2;
    const uint64_t a0 = a->d[0], a1 = a->d[1], a2 = a->d[2], a3 = a->d[3], a4 = a->d[4],
                   a5 = a->d[5], a6 = a->d[6], a7 = a->d[7], a8 = a->d[8];
    SECP256K1_SCALAR_VERIFY(a);

    r->v[0] =  a0                   & M62;
    r->v[1] = (a0 >> 62 | a1 <<  2) & M62;
    r->v[2] = (a1 >> 60 | a2 <<  4) & M62;
    r->v[3] = (a2 >> 58 | a3 <<  6) & M62;
    r->v[4] = (a3 >> 56 | a4 <<  8) & M62;
    r->v[5] = (a4 >> 54 | a5 << 10) & M62;
    r->v[6] = (a5 >> 52 | a6 << 12) & M62;
    r->v[7] = (a6 >> 50 | a7 << 14) & M62;
    r->v[8] =  a7 >> 48 | a8 << 16;
}

static const secp256k1_modinv64_modinfo secp256k1_const_modinfo_scalar = {
    {{0x3B6FB71E91386409LL, 0x2ED726E226711EBALL, 0x3CC0148F709A5D03LL,
      0x21A1E0EFCBE59ADFLL, 0x3FFFFFFFFFFFFA51LL, 0x3FFFFFFFFFFFFFFFLL,
      0x3FFFFFFFFFFFFFFFLL, 0x3FFFFFFFFFFFFFFFLL, 0x1FFFFFFLL}},
    0x22D0A33286566A39LL
};

static void secp256k1_scalar_inverse(secp256k1_scalar *r, const secp256k1_scalar *x) {
    secp256k1_modinv64_signed62 s;
#ifdef VERIFY
    int zero_in = secp256k1_scalar_is_zero(x);
#endif
    SECP256K1_SCALAR_VERIFY(x);

    secp256k1_scalar_to_signed62(&s, x);
    secp256k1_modinv64(&s, &secp256k1_const_modinfo_scalar);
    secp256k1_scalar_from_signed62(r, &s);

    SECP256K1_SCALAR_VERIFY(r);
    VERIFY_CHECK(secp256k1_scalar_is_zero(r) == zero_in);
}

static void secp256k1_scalar_inverse_var(secp256k1_scalar *r, const secp256k1_scalar *x) {
    secp256k1_modinv64_signed62 s;
#ifdef VERIFY
    int zero_in = secp256k1_scalar_is_zero(x);
#endif
    SECP256K1_SCALAR_VERIFY(x);

    secp256k1_scalar_to_signed62(&s, x);
    secp256k1_modinv64_var(&s, &secp256k1_const_modinfo_scalar);
    secp256k1_scalar_from_signed62(r, &s);

    SECP256K1_SCALAR_VERIFY(r);
    VERIFY_CHECK(secp256k1_scalar_is_zero(r) == zero_in);
}

SECP256K1_INLINE static int secp256k1_scalar_is_even(const secp256k1_scalar *a) {
    SECP256K1_SCALAR_VERIFY(a);

    return !(a->d[0] & 1);
}

#endif /* SECP256K1_SCALAR_9X64_REPR_IMPL_H */
