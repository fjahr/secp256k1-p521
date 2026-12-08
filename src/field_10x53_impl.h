/***********************************************************************
 * Copyright (c) 2013, 2014 Pieter Wuille                              *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_REPR_IMPL_H
#define SECP256K1_FIELD_REPR_IMPL_H

#include "checkmem.h"
#include "util.h"
#include "field.h"
#include "modinv64_9x62_impl.h"

#include "field_10x53_int128_impl.h"

#ifdef VERIFY
static void secp256k1_fe_impl_verify(const secp256k1_fe *a) {
    const uint64_t *d = a->n;
    int m = a->normalized ? 1 : 2 * a->magnitude;
   /* The field prime is 2^521 - 1, so each of its limbs is all ones. */
    VERIFY_CHECK(d[0] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[1] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[2] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[3] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[4] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[5] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[6] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[7] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[8] <= 0x1FFFFFFFFFFFFFULL * m);
    VERIFY_CHECK(d[9] <= 0x000FFFFFFFFFFFULL * m);
    if (a->normalized) {
        if ((d[9] == 0x000FFFFFFFFFFFULL) && ((d[8] & d[7] & d[6] & d[5] & d[4] & d[3] & d[2] & d[1]) == 0x1FFFFFFFFFFFFFULL)) {
            VERIFY_CHECK(d[0] < 0x1FFFFFFFFFFFFFULL);
        }
    }
}
#endif

static void secp256k1_fe_impl_get_bounds(secp256k1_fe *r, int m) {
    r->n[0] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[1] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[2] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[3] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[4] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[5] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[6] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[7] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[8] = 0x1FFFFFFFFFFFFFULL * 2 * m;
    r->n[9] = 0x000FFFFFFFFFFFULL * 2 * m;
}

static void secp256k1_fe_impl_normalize(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t9 >> 44; t9 &= 0x000FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x;
    t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL;
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL; m &= t5;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL; m &= t6;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL; m &= t7;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL; m &= t8;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 521 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t9 >> 44) | ((t9 == 0x000FFFFFFFFFFFULL) & (m == 0x1FFFFFFFFFFFFFULL)
        & (t0 >= 0x1FFFFFFFFFFFFFULL));

    /* Apply the final reduction (for constant-time behaviour, we do it always) */
    t0 += x;
    t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL;
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL;

    /* If t9 didn't carry to bit 44 already, then it should have after any final reduction */
    VERIFY_CHECK(t9 >> 44 == x);

    /* Mask off the possible multiple of 2^521 from the final reduction */
    t9 &= 0x000FFFFFFFFFFFULL;

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static void secp256k1_fe_impl_normalize_weak(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t9 >> 44; t9 &= 0x000FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x;
    t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL;
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 521 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static void secp256k1_fe_impl_normalize_var(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t m;
    uint64_t x = t9 >> 44; t9 &= 0x000FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x;
    t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL;
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL; m = t1;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL; m &= t2;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL; m &= t3;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL; m &= t4;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL; m &= t5;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL; m &= t6;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL; m &= t7;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL; m &= t8;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 521 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    /* At most a single final reduction is needed; check if the value is >= the field characteristic */
    x = (t9 >> 44) | ((t9 == 0x000FFFFFFFFFFFULL) & (m == 0x1FFFFFFFFFFFFFULL)
        & (t0 >= 0x1FFFFFFFFFFFFFULL));

    if (x) {
        t0 += 1;
        t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL;
        t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL;
        t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL;
        t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL;
        t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL;
        t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL;
        t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL;
        t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL;
        t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL;

        /* If t9 didn't carry to bit 44 already, then it should have after any final reduction */
        VERIFY_CHECK(t9 >> 44 == x);

        /* Mask off the possible multiple of 2^521 from the final reduction */
        t9 &= 0x000FFFFFFFFFFFULL;
    }

    r->n[0] = t0; r->n[1] = t1; r->n[2] = t2; r->n[3] = t3; r->n[4] = t4;
    r->n[5] = t5; r->n[6] = t6; r->n[7] = t7; r->n[8] = t8; r->n[9] = t9;
}

static int secp256k1_fe_impl_normalizes_to_zero(const secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    uint64_t z0, z1;

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    uint64_t x = t9 >> 44; t9 &= 0x000FFFFFFFFFFFULL;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x;
    t1 += (t0 >> 53); t0 &= 0x1FFFFFFFFFFFFFULL; z0  = t0; z1  = t0;
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL; z0 |= t8; z1 &= t8;
                                                 z0 |= t9; z1 &= t9 ^ 0x1FF00000000000ULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 521 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    return (z0 == 0) | (z1 == 0x1FFFFFFFFFFFFFULL);
}

static int secp256k1_fe_impl_normalizes_to_zero_var(const secp256k1_fe *r) {
    uint64_t t0, t1, t2, t3, t4, t5, t6, t7, t8, t9;
    uint64_t z0, z1;
    uint64_t x;

    t0 = r->n[0];
    t9 = r->n[9];

    /* Reduce t9 at the start so there will be at most a single carry from the first pass */
    x = t9 >> 44;

    /* The first pass ensures the magnitude is 1, ... */
    t0 += x;

    /* z0 tracks a possible raw value of 0, z1 tracks a possible raw value of P */
    z0 = t0 & 0x1FFFFFFFFFFFFFULL;
    z1 = z0;

    /* Fast return path should catch the majority of cases */
    if ((z0 != 0ULL) & (z1 != 0x1FFFFFFFFFFFFFULL)) {
        return 0;
    }

    t1 = r->n[1];
    t2 = r->n[2];
    t3 = r->n[3];
    t4 = r->n[4];
    t5 = r->n[5];
    t6 = r->n[6];
    t7 = r->n[7];
    t8 = r->n[8];

    t9 &= 0x000FFFFFFFFFFFULL;

    t1 += (t0 >> 53);
    t2 += (t1 >> 53); t1 &= 0x1FFFFFFFFFFFFFULL; z0 |= t1; z1 &= t1;
    t3 += (t2 >> 53); t2 &= 0x1FFFFFFFFFFFFFULL; z0 |= t2; z1 &= t2;
    t4 += (t3 >> 53); t3 &= 0x1FFFFFFFFFFFFFULL; z0 |= t3; z1 &= t3;
    t5 += (t4 >> 53); t4 &= 0x1FFFFFFFFFFFFFULL; z0 |= t4; z1 &= t4;
    t6 += (t5 >> 53); t5 &= 0x1FFFFFFFFFFFFFULL; z0 |= t5; z1 &= t5;
    t7 += (t6 >> 53); t6 &= 0x1FFFFFFFFFFFFFULL; z0 |= t6; z1 &= t6;
    t8 += (t7 >> 53); t7 &= 0x1FFFFFFFFFFFFFULL; z0 |= t7; z1 &= t7;
    t9 += (t8 >> 53); t8 &= 0x1FFFFFFFFFFFFFULL; z0 |= t8; z1 &= t8;
                                                 z0 |= t9; z1 &= t9 ^ 0x1FF00000000000ULL;

    /* ... except for a possible carry at bit 44 of t9 (i.e. bit 521 of the field element) */
    VERIFY_CHECK(t9 >> 45 == 0);

    return (z0 == 0) | (z1 == 0x1FFFFFFFFFFFFFULL);
}

SECP256K1_INLINE static void secp256k1_fe_impl_set_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] = a;
    r->n[1] = r->n[2] = r->n[3] = r->n[4] = r->n[5] = r->n[6] = r->n[7] = r->n[8] = r->n[9] = 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_zero(const secp256k1_fe *a) {
    const uint64_t *t = a->n;
    return (t[0] | t[1] | t[2] | t[3] | t[4] | t[5] | t[6] | t[7] | t[8] | t[9]) == 0;
}

SECP256K1_INLINE static int secp256k1_fe_impl_is_odd(const secp256k1_fe *a) {
    return a->n[0] & 1;
}

static int secp256k1_fe_impl_cmp_var(const secp256k1_fe *a, const secp256k1_fe *b) {
    int i;
    for (i = 9; i >= 0; i--) {
        if (a->n[i] > b->n[i]) {
            return 1;
        }
        if (a->n[i] < b->n[i]) {
            return -1;
        }
    }
    return 0;
}

static void secp256k1_fe_impl_set_b32_mod(secp256k1_fe *r, const unsigned char *a) {
    r->n[0] = (uint64_t)a[65]
            | ((uint64_t)a[64] << 8)
            | ((uint64_t)a[63] << 16)
            | ((uint64_t)a[62] << 24)
            | ((uint64_t)a[61] << 32)
            | ((uint64_t)a[60] << 40)
            | ((uint64_t)(a[59] & 0x1F) << 48);
    r->n[1] = (uint64_t)(a[59] >> 5)
            | ((uint64_t)a[58] << 3)
            | ((uint64_t)a[57] << 11)
            | ((uint64_t)a[56] << 19)
            | ((uint64_t)a[55] << 27)
            | ((uint64_t)a[54] << 35)
            | ((uint64_t)a[53] << 43)
            | ((uint64_t)(a[52] & 0x3) << 51);
    r->n[2] = (uint64_t)(a[52] >> 2)
            | ((uint64_t)a[51] << 6)
            | ((uint64_t)a[50] << 14)
            | ((uint64_t)a[49] << 22)
            | ((uint64_t)a[48] << 30)
            | ((uint64_t)a[47] << 38)
            | ((uint64_t)(a[46] & 0x7F) << 46);
    r->n[3] = (uint64_t)(a[46] >> 7)
            | ((uint64_t)a[45] << 1)
            | ((uint64_t)a[44] << 9)
            | ((uint64_t)a[43] << 17)
            | ((uint64_t)a[42] << 25)
            | ((uint64_t)a[41] << 33)
            | ((uint64_t)a[40] << 41)
            | ((uint64_t)(a[39] & 0xF) << 49);
    r->n[4] = (uint64_t)(a[39] >> 4)
            | ((uint64_t)a[38] << 4)
            | ((uint64_t)a[37] << 12)
            | ((uint64_t)a[36] << 20)
            | ((uint64_t)a[35] << 28)
            | ((uint64_t)a[34] << 36)
            | ((uint64_t)a[33] << 44)
            | ((uint64_t)(a[32] & 0x1) << 52);
    r->n[5] = (uint64_t)(a[32] >> 1)
            | ((uint64_t)a[31] << 7)
            | ((uint64_t)a[30] << 15)
            | ((uint64_t)a[29] << 23)
            | ((uint64_t)a[28] << 31)
            | ((uint64_t)a[27] << 39)
            | ((uint64_t)(a[26] & 0x3F) << 47);
    r->n[6] = (uint64_t)(a[26] >> 6)
            | ((uint64_t)a[25] << 2)
            | ((uint64_t)a[24] << 10)
            | ((uint64_t)a[23] << 18)
            | ((uint64_t)a[22] << 26)
            | ((uint64_t)a[21] << 34)
            | ((uint64_t)a[20] << 42)
            | ((uint64_t)(a[19] & 0x7) << 50);
    r->n[7] = (uint64_t)(a[19] >> 3)
            | ((uint64_t)a[18] << 5)
            | ((uint64_t)a[17] << 13)
            | ((uint64_t)a[16] << 21)
            | ((uint64_t)a[15] << 29)
            | ((uint64_t)a[14] << 37)
            | ((uint64_t)a[13] << 45);
    r->n[8] = (uint64_t)a[12]
            | ((uint64_t)a[11] << 8)
            | ((uint64_t)a[10] << 16)
            | ((uint64_t)a[9] << 24)
            | ((uint64_t)a[8] << 32)
            | ((uint64_t)a[7] << 40)
            | ((uint64_t)(a[6] & 0x1F) << 48);
    r->n[9] = (uint64_t)(a[6] >> 5)
            | ((uint64_t)a[5] << 3)
            | ((uint64_t)a[4] << 11)
            | ((uint64_t)a[3] << 19)
            | ((uint64_t)a[2] << 27)
            | ((uint64_t)a[1] << 35)
            | ((uint64_t)(a[0] & 0x1) << 43);
    /* The 7 bits from bit 521 on fold back as they are, because 2^521 = 1 (mod p). */
    r->n[0] += a[0] >> 1;
}

static int secp256k1_fe_impl_set_b32_limit(secp256k1_fe *r, const unsigned char *a) {
    secp256k1_fe_impl_set_b32_mod(r, a);
    /* The value is at least p if one of the 7 bits from bit 521 on is set, or if the 521 bits below are all ones. */
    return !((a[0] >> 1) | ((r->n[9] == 0x000FFFFFFFFFFFULL) & ((r->n[8] & r->n[7] & r->n[6] & r->n[5] & r->n[4] & r->n[3] & r->n[2] & r->n[1]) == 0x1FFFFFFFFFFFFFULL) & (r->n[0] >= 0x1FFFFFFFFFFFFFULL)));
}

/** Convert a field element to a 66-byte big endian value. Requires the input to be normalized */
static void secp256k1_fe_impl_get_b32(unsigned char *r, const secp256k1_fe *a) {
    /* The first two bytes hold bits 512 to 520. */
    r[0] = (a->n[9] >> 43) & 0xFF;
    r[1] = (a->n[9] >> 35) & 0xFF;
    secp256k1_write_be64(&r[2], (a->n[9] << 29) | (a->n[8] >> 24));
    secp256k1_write_be64(&r[10], (a->n[8] << 40) | (a->n[7] >> 13));
    secp256k1_write_be64(&r[18], (a->n[7] << 51) | (a->n[6] >> 2));
    secp256k1_write_be64(&r[26], (a->n[6] << 62) | (a->n[5] << 9) | (a->n[4] >> 44));
    secp256k1_write_be64(&r[34], (a->n[4] << 20) | (a->n[3] >> 33));
    secp256k1_write_be64(&r[42], (a->n[3] << 31) | (a->n[2] >> 22));
    secp256k1_write_be64(&r[50], (a->n[2] << 42) | (a->n[1] >> 11));
    secp256k1_write_be64(&r[58], (a->n[1] << 53) | a->n[0]);
}

SECP256K1_INLINE static void secp256k1_fe_impl_negate_unchecked(secp256k1_fe *r, const secp256k1_fe *a, int m) {
    /* For all legal values of m (0..31), the following properties hold: */
    VERIFY_CHECK(0x1FFFFFFFFFFFFFULL * 2 * (m + 1) >= 0x1FFFFFFFFFFFFFULL * 2 * m);
    VERIFY_CHECK(0x000FFFFFFFFFFFULL * 2 * (m + 1) >= 0x000FFFFFFFFFFFULL * 2 * m);

    /* Due to the properties above, the left hand in the subtractions below is never less than
     * the right hand. */
    r->n[0] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[0];
    r->n[1] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[1];
    r->n[2] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[2];
    r->n[3] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[3];
    r->n[4] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[4];
    r->n[5] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[5];
    r->n[6] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[6];
    r->n[7] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[7];
    r->n[8] = 0x1FFFFFFFFFFFFFULL * 2 * (m + 1) - a->n[8];
    r->n[9] = 0x000FFFFFFFFFFFULL * 2 * (m + 1) - a->n[9];
}

SECP256K1_INLINE static void secp256k1_fe_impl_mul_int_unchecked(secp256k1_fe *r, int a) {
    r->n[0] *= a;
    r->n[1] *= a;
    r->n[2] *= a;
    r->n[3] *= a;
    r->n[4] *= a;
    r->n[5] *= a;
    r->n[6] *= a;
    r->n[7] *= a;
    r->n[8] *= a;
    r->n[9] *= a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add_int(secp256k1_fe *r, int a) {
    r->n[0] += a;
}

SECP256K1_INLINE static void secp256k1_fe_impl_add(secp256k1_fe *r, const secp256k1_fe *a) {
    r->n[0] += a->n[0];
    r->n[1] += a->n[1];
    r->n[2] += a->n[2];
    r->n[3] += a->n[3];
    r->n[4] += a->n[4];
    r->n[5] += a->n[5];
    r->n[6] += a->n[6];
    r->n[7] += a->n[7];
    r->n[8] += a->n[8];
    r->n[9] += a->n[9];
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_mul(secp256k1_fe *r, const secp256k1_fe *a, const secp256k1_fe * SECP256K1_RESTRICT b) {
    secp256k1_fe_mul_inner(r->n, a->n, b->n);
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_impl_sqr(secp256k1_fe *r, const secp256k1_fe *a) {
    secp256k1_fe_sqr_inner(r->n, a->n);
}

SECP256K1_INLINE static void secp256k1_fe_impl_cmov(secp256k1_fe *r, const secp256k1_fe *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
    r->n[8] = (r->n[8] & mask0) | (a->n[8] & mask1);
    r->n[9] = (r->n[9] & mask0) | (a->n[9] & mask1);
}

static SECP256K1_INLINE void secp256k1_fe_impl_half(secp256k1_fe *r) {
    uint64_t t0 = r->n[0], t1 = r->n[1], t2 = r->n[2], t3 = r->n[3], t4 = r->n[4],
             t5 = r->n[5], t6 = r->n[6], t7 = r->n[7], t8 = r->n[8], t9 = r->n[9];
    uint64_t one = (uint64_t)1;
    uint64_t mask = -(t0 & one) >> 11;

    /* Bounds analysis (over the rationals).
     *
     * Let m = r->magnitude
     *     C = 0x1FFFFFFFFFFFFFULL * 2
     *     D = 0x000FFFFFFFFFFFULL * 2
     *
     * Initial bounds: t0..t8 <= C * m
     *                     t9 <= D * m
     */

    t0 += mask;
    t1 += mask;
    t2 += mask;
    t3 += mask;
    t4 += mask;
    t5 += mask;
    t6 += mask;
    t7 += mask;
    t8 += mask;
    t9 += mask >> 9;

    VERIFY_CHECK((t0 & one) == 0);

    /* t0..t8: added <= C/2
     *     t9: added <= D/2
     *
     * Current bounds: t0..t8 <= C * (m + 1/2)
     *                     t9 <= D * (m + 1/2)
     */

    r->n[0] = (t0 >> 1) + ((t1 & one) << 52);
    r->n[1] = (t1 >> 1) + ((t2 & one) << 52);
    r->n[2] = (t2 >> 1) + ((t3 & one) << 52);
    r->n[3] = (t3 >> 1) + ((t4 & one) << 52);
    r->n[4] = (t4 >> 1) + ((t5 & one) << 52);
    r->n[5] = (t5 >> 1) + ((t6 & one) << 52);
    r->n[6] = (t6 >> 1) + ((t7 & one) << 52);
    r->n[7] = (t7 >> 1) + ((t8 & one) << 52);
    r->n[8] = (t8 >> 1) + ((t9 & one) << 52);
    r->n[9] = (t9 >> 1);

    /* t0..t8: shifted right and added <= C/4 + 1/2
     *     t9: shifted right
     *
     * Current bounds: t0..t8 <= C * (m/2 + 1/2)
     *                     t9 <= D * (m/2 + 1/4)
     *
     * Therefore the output magnitude (M) has to be set such that:
     *     t0..t8: C * M >= C * (m/2 + 1/2)
     *         t9: D * M >= D * (m/2 + 1/4)
     *
     * It suffices for all limbs that, for any input magnitude m:
     *     M >= m/2 + 1/2
     *
     * and since we want the smallest such integer value for M:
     *     M == floor(m/2) + 1
     */
}

static SECP256K1_INLINE void secp256k1_fe_storage_cmov(secp256k1_fe_storage *r, const secp256k1_fe_storage *a, int flag) {
    uint64_t mask0, mask1;
    volatile int vflag = flag;
    VERIFY_CHECK(flag == 0 || flag == 1);
    SECP256K1_CHECKMEM_CHECK_VERIFY(r->n, sizeof(r->n));
    mask0 = vflag + ~((uint64_t)0);
    mask1 = ~mask0;
    r->n[0] = (r->n[0] & mask0) | (a->n[0] & mask1);
    r->n[1] = (r->n[1] & mask0) | (a->n[1] & mask1);
    r->n[2] = (r->n[2] & mask0) | (a->n[2] & mask1);
    r->n[3] = (r->n[3] & mask0) | (a->n[3] & mask1);
    r->n[4] = (r->n[4] & mask0) | (a->n[4] & mask1);
    r->n[5] = (r->n[5] & mask0) | (a->n[5] & mask1);
    r->n[6] = (r->n[6] & mask0) | (a->n[6] & mask1);
    r->n[7] = (r->n[7] & mask0) | (a->n[7] & mask1);
    r->n[8] = (r->n[8] & mask0) | (a->n[8] & mask1);
}

static void secp256k1_fe_impl_to_storage(secp256k1_fe_storage *r, const secp256k1_fe *a) {
    r->n[0] = a->n[0] | a->n[1] << 53;
    r->n[1] = a->n[1] >> 11 | a->n[2] << 42;
    r->n[2] = a->n[2] >> 22 | a->n[3] << 31;
    r->n[3] = a->n[3] >> 33 | a->n[4] << 20;
    r->n[4] = a->n[4] >> 44 | a->n[5] << 9 | a->n[6] << 62;
    r->n[5] = a->n[6] >> 2 | a->n[7] << 51;
    r->n[6] = a->n[7] >> 13 | a->n[8] << 40;
    r->n[7] = a->n[8] >> 24 | a->n[9] << 29;
    r->n[8] = a->n[9] >> 35;
}

static SECP256K1_INLINE void secp256k1_fe_impl_from_storage(secp256k1_fe *r, const secp256k1_fe_storage *a) {
    r->n[0] = a->n[0] & 0x1FFFFFFFFFFFFFULL;
    r->n[1] = (a->n[0] >> 53 | a->n[1] << 11) & 0x1FFFFFFFFFFFFFULL;
    r->n[2] = (a->n[1] >> 42 | a->n[2] << 22) & 0x1FFFFFFFFFFFFFULL;
    r->n[3] = (a->n[2] >> 31 | a->n[3] << 33) & 0x1FFFFFFFFFFFFFULL;
    r->n[4] = (a->n[3] >> 20 | a->n[4] << 44) & 0x1FFFFFFFFFFFFFULL;
    r->n[5] = (a->n[4] >> 9) & 0x1FFFFFFFFFFFFFULL;
    r->n[6] = (a->n[4] >> 62 | a->n[5] << 2) & 0x1FFFFFFFFFFFFFULL;
    r->n[7] = (a->n[5] >> 51 | a->n[6] << 13) & 0x1FFFFFFFFFFFFFULL;
    r->n[8] = (a->n[6] >> 40 | a->n[7] << 24) & 0x1FFFFFFFFFFFFFULL;
    r->n[9] = a->n[7] >> 29 | a->n[8] << 35;
}

static void secp256k1_fe_from_signed62(secp256k1_fe *r, const secp256k1_modinv64_signed62 *a) {
    const uint64_t M53 = UINT64_MAX >> 11;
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

    r->n[0] =  a0                   & M53;
    r->n[1] = (a0 >> 53 | a1 <<  9) & M53;
    r->n[2] = (a1 >> 44 | a2 << 18) & M53;
    r->n[3] = (a2 >> 35 | a3 << 27) & M53;
    r->n[4] = (a3 >> 26 | a4 << 36) & M53;
    r->n[5] = (a4 >> 17 | a5 << 45) & M53;
    r->n[6] = (a5 >>  8)            & M53;
    r->n[7] = (a5 >> 61 | a6 <<  1) & M53;
    r->n[8] = (a6 >> 52 | a7 << 10) & M53;
    r->n[9] = (a7 >> 43 | a8 << 19);
}

static void secp256k1_fe_to_signed62(secp256k1_modinv64_signed62 *r, const secp256k1_fe *a) {
    const uint64_t M62 = UINT64_MAX >> 2;
    const uint64_t a0 = a->n[0], a1 = a->n[1], a2 = a->n[2], a3 = a->n[3], a4 = a->n[4],
                   a5 = a->n[5], a6 = a->n[6], a7 = a->n[7], a8 = a->n[8], a9 = a->n[9];

    r->v[0] = (a0       | a1 << 53) & M62;
    r->v[1] = (a1 >>  9 | a2 << 44) & M62;
    r->v[2] = (a2 >> 18 | a3 << 35) & M62;
    r->v[3] = (a3 >> 27 | a4 << 26) & M62;
    r->v[4] = (a4 >> 36 | a5 << 17) & M62;
    r->v[5] = (a5 >> 45 | a6 <<  8 | a7 << 61) & M62;
    r->v[6] = (a7 >>  1 | a8 << 52) & M62;
    r->v[7] = (a8 >> 10 | a9 << 43) & M62;
    r->v[8] =  a9 >> 19;
}

static const secp256k1_modinv64_modinfo secp256k1_const_modinfo_fe = {
    {{-1, 0, 0, 0, 0, 0, 0, 0, 33554432}},
    0x3FFFFFFFFFFFFFFFLL
};

static void secp256k1_fe_impl_inv(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static void secp256k1_fe_impl_inv_var(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe tmp = *x;
    secp256k1_modinv64_signed62 s;

    secp256k1_fe_normalize_var(&tmp);
    secp256k1_fe_to_signed62(&s, &tmp);
    secp256k1_modinv64_var(&s, &secp256k1_const_modinfo_fe);
    secp256k1_fe_from_signed62(r, &s);
}

static int secp256k1_fe_impl_is_square_var(const secp256k1_fe *x) {
    secp256k1_fe tmp;
    secp256k1_modinv64_signed62 s;
    int jac, ret;

    tmp = *x;
    secp256k1_fe_normalize_var(&tmp);
    /* secp256k1_jacobi64_maybe_var cannot deal with input 0. */
    if (secp256k1_fe_is_zero(&tmp)) return 1;
    secp256k1_fe_to_signed62(&s, &tmp);
    jac = secp256k1_jacobi64_maybe_var(&s, &secp256k1_const_modinfo_fe);
    if (jac == 0) {
        /* secp256k1_jacobi64_maybe_var failed to compute the Jacobi symbol. Fall back
         * to computing a square root. This should be extremely rare with random
         * input (except in VERIFY mode, where a lower iteration count is used). */
        secp256k1_fe dummy;
        ret = secp256k1_fe_sqrt(&dummy, &tmp);
    } else {
        ret = jac >= 0;
    }
    return ret;
}

#endif /* SECP256K1_FIELD_REPR_IMPL_H */
