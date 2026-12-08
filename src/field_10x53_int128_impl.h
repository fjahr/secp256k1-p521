/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_FIELD_INNER10X53_IMPL_H
#define SECP256K1_FIELD_INNER10X53_IMPL_H

#include <stdint.h>

#include "int128.h"
#include "util.h"

#define VERIFY_BITS(x, n) VERIFY_CHECK(((x) >> (n)) == 0)
#define VERIFY_BITS_128(x, n) VERIFY_CHECK(secp256k1_u128_check_bits((x), (n)))

/* Multiplication and squaring modulo p = 2^521 - 1, for field elements with
 * ten limbs in base 2^53.
 *
 * Both functions work in three steps.
 *
 * 1. Compute the column sums pk = sum(a[i] * b[k-i]) for k = 0..18 and carry
 *    from each column into the next. This gives the product as 20 digits
 *    t[0..19] in base 2^53.
 * 2. Fold the upper ten digits into the lower ten. As 10 * 53 = 530 and
 *    2^530 = 2^9 * 2^521 = 2^9 (mod p), digit t[k+10] is shifted left by 9
 *    bits and added to digit k.
 * 3. Add what is left above bit 521 to the lowest limb, and carry once into
 *    the second limb.
 *
 * The interleaved method of field_5x52_int128_impl.h needs fewer carries. The
 * method here has bounds that are simpler to check:
 *
 * - The limbs of the inputs are below 2^57, and the top limb is below 2^48.
 *   That is what magnitude 8 allows.
 * - A product of two limbs is below 2^114. A column has at most ten of them
 *   and a carry below 2^65, so the accumulator stays below 2^118.
 * - In step 2 a shifted digit is below 2^62 and a carry below 2^10, so the sums
 *   stay below 2^63 and fit in 64 bits. The carry out of the last one is
 *   at most 1.
 * - The output has r[1] at most 2^53, r[9] below 2^44 and all other limbs
 *   below 2^53. That is magnitude 1.
 */

SECP256K1_FORCE_INLINE static void secp256k1_fe_mul_inner(uint64_t *r, const uint64_t *a, const uint64_t * SECP256K1_RESTRICT b) {
    secp256k1_uint128 c;
    uint64_t t[20];
    uint64_t d, x;
    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],
                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8], a9 = a[9];
    const uint64_t M = 0x1FFFFFFFFFFFFFULL;

    VERIFY_BITS(a[0], 57);
    VERIFY_BITS(a[1], 57);
    VERIFY_BITS(a[2], 57);
    VERIFY_BITS(a[3], 57);
    VERIFY_BITS(a[4], 57);
    VERIFY_BITS(a[5], 57);
    VERIFY_BITS(a[6], 57);
    VERIFY_BITS(a[7], 57);
    VERIFY_BITS(a[8], 57);
    VERIFY_BITS(a[9], 48);
    VERIFY_BITS(b[0], 57);
    VERIFY_BITS(b[1], 57);
    VERIFY_BITS(b[2], 57);
    VERIFY_BITS(b[3], 57);
    VERIFY_BITS(b[4], 57);
    VERIFY_BITS(b[5], 57);
    VERIFY_BITS(b[6], 57);
    VERIFY_BITS(b[7], 57);
    VERIFY_BITS(b[8], 57);
    VERIFY_BITS(b[9], 48);
    VERIFY_CHECK(r != b);
    VERIFY_CHECK(a != b);

    /* Step 1: t = a * b. */
    /* p0 */
    secp256k1_u128_mul(&c, a0, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p1 */
    secp256k1_u128_accum_mul(&c, a0, b[1]);
    secp256k1_u128_accum_mul(&c, a1, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p2 */
    secp256k1_u128_accum_mul(&c, a0, b[2]);
    secp256k1_u128_accum_mul(&c, a1, b[1]);
    secp256k1_u128_accum_mul(&c, a2, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p3 */
    secp256k1_u128_accum_mul(&c, a0, b[3]);
    secp256k1_u128_accum_mul(&c, a1, b[2]);
    secp256k1_u128_accum_mul(&c, a2, b[1]);
    secp256k1_u128_accum_mul(&c, a3, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p4 */
    secp256k1_u128_accum_mul(&c, a0, b[4]);
    secp256k1_u128_accum_mul(&c, a1, b[3]);
    secp256k1_u128_accum_mul(&c, a2, b[2]);
    secp256k1_u128_accum_mul(&c, a3, b[1]);
    secp256k1_u128_accum_mul(&c, a4, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p5 */
    secp256k1_u128_accum_mul(&c, a0, b[5]);
    secp256k1_u128_accum_mul(&c, a1, b[4]);
    secp256k1_u128_accum_mul(&c, a2, b[3]);
    secp256k1_u128_accum_mul(&c, a3, b[2]);
    secp256k1_u128_accum_mul(&c, a4, b[1]);
    secp256k1_u128_accum_mul(&c, a5, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p6 */
    secp256k1_u128_accum_mul(&c, a0, b[6]);
    secp256k1_u128_accum_mul(&c, a1, b[5]);
    secp256k1_u128_accum_mul(&c, a2, b[4]);
    secp256k1_u128_accum_mul(&c, a3, b[3]);
    secp256k1_u128_accum_mul(&c, a4, b[2]);
    secp256k1_u128_accum_mul(&c, a5, b[1]);
    secp256k1_u128_accum_mul(&c, a6, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p7 */
    secp256k1_u128_accum_mul(&c, a0, b[7]);
    secp256k1_u128_accum_mul(&c, a1, b[6]);
    secp256k1_u128_accum_mul(&c, a2, b[5]);
    secp256k1_u128_accum_mul(&c, a3, b[4]);
    secp256k1_u128_accum_mul(&c, a4, b[3]);
    secp256k1_u128_accum_mul(&c, a5, b[2]);
    secp256k1_u128_accum_mul(&c, a6, b[1]);
    secp256k1_u128_accum_mul(&c, a7, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[7] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p8 */
    secp256k1_u128_accum_mul(&c, a0, b[8]);
    secp256k1_u128_accum_mul(&c, a1, b[7]);
    secp256k1_u128_accum_mul(&c, a2, b[6]);
    secp256k1_u128_accum_mul(&c, a3, b[5]);
    secp256k1_u128_accum_mul(&c, a4, b[4]);
    secp256k1_u128_accum_mul(&c, a5, b[3]);
    secp256k1_u128_accum_mul(&c, a6, b[2]);
    secp256k1_u128_accum_mul(&c, a7, b[1]);
    secp256k1_u128_accum_mul(&c, a8, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[8] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p9 */
    secp256k1_u128_accum_mul(&c, a0, b[9]);
    secp256k1_u128_accum_mul(&c, a1, b[8]);
    secp256k1_u128_accum_mul(&c, a2, b[7]);
    secp256k1_u128_accum_mul(&c, a3, b[6]);
    secp256k1_u128_accum_mul(&c, a4, b[5]);
    secp256k1_u128_accum_mul(&c, a5, b[4]);
    secp256k1_u128_accum_mul(&c, a6, b[3]);
    secp256k1_u128_accum_mul(&c, a7, b[2]);
    secp256k1_u128_accum_mul(&c, a8, b[1]);
    secp256k1_u128_accum_mul(&c, a9, b[0]);
    VERIFY_BITS_128(&c, 118);
    t[9] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p10 */
    secp256k1_u128_accum_mul(&c, a1, b[9]);
    secp256k1_u128_accum_mul(&c, a2, b[8]);
    secp256k1_u128_accum_mul(&c, a3, b[7]);
    secp256k1_u128_accum_mul(&c, a4, b[6]);
    secp256k1_u128_accum_mul(&c, a5, b[5]);
    secp256k1_u128_accum_mul(&c, a6, b[4]);
    secp256k1_u128_accum_mul(&c, a7, b[3]);
    secp256k1_u128_accum_mul(&c, a8, b[2]);
    secp256k1_u128_accum_mul(&c, a9, b[1]);
    VERIFY_BITS_128(&c, 118);
    t[10] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p11 */
    secp256k1_u128_accum_mul(&c, a2, b[9]);
    secp256k1_u128_accum_mul(&c, a3, b[8]);
    secp256k1_u128_accum_mul(&c, a4, b[7]);
    secp256k1_u128_accum_mul(&c, a5, b[6]);
    secp256k1_u128_accum_mul(&c, a6, b[5]);
    secp256k1_u128_accum_mul(&c, a7, b[4]);
    secp256k1_u128_accum_mul(&c, a8, b[3]);
    secp256k1_u128_accum_mul(&c, a9, b[2]);
    VERIFY_BITS_128(&c, 118);
    t[11] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p12 */
    secp256k1_u128_accum_mul(&c, a3, b[9]);
    secp256k1_u128_accum_mul(&c, a4, b[8]);
    secp256k1_u128_accum_mul(&c, a5, b[7]);
    secp256k1_u128_accum_mul(&c, a6, b[6]);
    secp256k1_u128_accum_mul(&c, a7, b[5]);
    secp256k1_u128_accum_mul(&c, a8, b[4]);
    secp256k1_u128_accum_mul(&c, a9, b[3]);
    VERIFY_BITS_128(&c, 118);
    t[12] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p13 */
    secp256k1_u128_accum_mul(&c, a4, b[9]);
    secp256k1_u128_accum_mul(&c, a5, b[8]);
    secp256k1_u128_accum_mul(&c, a6, b[7]);
    secp256k1_u128_accum_mul(&c, a7, b[6]);
    secp256k1_u128_accum_mul(&c, a8, b[5]);
    secp256k1_u128_accum_mul(&c, a9, b[4]);
    VERIFY_BITS_128(&c, 118);
    t[13] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p14 */
    secp256k1_u128_accum_mul(&c, a5, b[9]);
    secp256k1_u128_accum_mul(&c, a6, b[8]);
    secp256k1_u128_accum_mul(&c, a7, b[7]);
    secp256k1_u128_accum_mul(&c, a8, b[6]);
    secp256k1_u128_accum_mul(&c, a9, b[5]);
    VERIFY_BITS_128(&c, 118);
    t[14] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p15 */
    secp256k1_u128_accum_mul(&c, a6, b[9]);
    secp256k1_u128_accum_mul(&c, a7, b[8]);
    secp256k1_u128_accum_mul(&c, a8, b[7]);
    secp256k1_u128_accum_mul(&c, a9, b[6]);
    VERIFY_BITS_128(&c, 118);
    t[15] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p16 */
    secp256k1_u128_accum_mul(&c, a7, b[9]);
    secp256k1_u128_accum_mul(&c, a8, b[8]);
    secp256k1_u128_accum_mul(&c, a9, b[7]);
    VERIFY_BITS_128(&c, 118);
    t[16] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p17 */
    secp256k1_u128_accum_mul(&c, a8, b[9]);
    secp256k1_u128_accum_mul(&c, a9, b[8]);
    VERIFY_BITS_128(&c, 118);
    t[17] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p18 */
    secp256k1_u128_accum_mul(&c, a9, b[9]);
    VERIFY_BITS_128(&c, 118);
    t[18] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    VERIFY_BITS_128(&c, 44);
    t[19] = secp256k1_u128_to_u64(&c);

    /* Step 2: [t19 .. t10] * 2^530 = [t19 .. t10] * 2^9 (mod p). */
    d = t[0] + (t[10] << 9);
    VERIFY_BITS(d, 63);
    r[0] = d & M; d >>= 53;
    d += t[1] + (t[11] << 9);
    VERIFY_BITS(d, 63);
    r[1] = d & M; d >>= 53;
    d += t[2] + (t[12] << 9);
    VERIFY_BITS(d, 63);
    r[2] = d & M; d >>= 53;
    d += t[3] + (t[13] << 9);
    VERIFY_BITS(d, 63);
    r[3] = d & M; d >>= 53;
    d += t[4] + (t[14] << 9);
    VERIFY_BITS(d, 63);
    r[4] = d & M; d >>= 53;
    d += t[5] + (t[15] << 9);
    VERIFY_BITS(d, 63);
    r[5] = d & M; d >>= 53;
    d += t[6] + (t[16] << 9);
    VERIFY_BITS(d, 63);
    r[6] = d & M; d >>= 53;
    d += t[7] + (t[17] << 9);
    VERIFY_BITS(d, 63);
    r[7] = d & M; d >>= 53;
    d += t[8] + (t[18] << 9);
    VERIFY_BITS(d, 63);
    r[8] = d & M; d >>= 53;
    d += t[9] + (t[19] << 9);
    VERIFY_BITS(d, 63);
    r[9] = d & M; d >>= 53;
    VERIFY_BITS(d, 1);

    /* Step 3: x collects everything from bit 521 upwards, which is the part of
     * r[9] above bit 44 and the carry out of r[9]. x * 2^521 = x (mod p). */
    x = (r[9] >> 44) | (d << 9);
    VERIFY_BITS(x, 10);
    r[9] &= M >> 9;
    r[0] += x;
    r[1] += r[0] >> 53; r[0] &= M;

    VERIFY_BITS(r[0], 53);
    VERIFY_CHECK(r[1] <= M + 1);
    VERIFY_BITS(r[2], 53);
    VERIFY_BITS(r[3], 53);
    VERIFY_BITS(r[4], 53);
    VERIFY_BITS(r[5], 53);
    VERIFY_BITS(r[6], 53);
    VERIFY_BITS(r[7], 53);
    VERIFY_BITS(r[8], 53);
    VERIFY_BITS(r[9], 44);
}

SECP256K1_FORCE_INLINE static void secp256k1_fe_sqr_inner(uint64_t *r, const uint64_t *a) {
    secp256k1_uint128 c;
    uint64_t t[20];
    uint64_t d, x;
    const uint64_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3], a4 = a[4],
                   a5 = a[5], a6 = a[6], a7 = a[7], a8 = a[8], a9 = a[9];
    const uint64_t M = 0x1FFFFFFFFFFFFFULL;

    VERIFY_BITS(a[0], 57);
    VERIFY_BITS(a[1], 57);
    VERIFY_BITS(a[2], 57);
    VERIFY_BITS(a[3], 57);
    VERIFY_BITS(a[4], 57);
    VERIFY_BITS(a[5], 57);
    VERIFY_BITS(a[6], 57);
    VERIFY_BITS(a[7], 57);
    VERIFY_BITS(a[8], 57);
    VERIFY_BITS(a[9], 48);

    /* Step 1: t = a * a. Products of two different limbs are counted twice. */
    /* p0 */
    secp256k1_u128_mul(&c, a0, a0);
    VERIFY_BITS_128(&c, 118);
    t[0] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p1 */
    secp256k1_u128_accum_mul(&c, a0*2, a1);
    VERIFY_BITS_128(&c, 118);
    t[1] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p2 */
    secp256k1_u128_accum_mul(&c, a0*2, a2);
    secp256k1_u128_accum_mul(&c, a1, a1);
    VERIFY_BITS_128(&c, 118);
    t[2] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p3 */
    secp256k1_u128_accum_mul(&c, a0*2, a3);
    secp256k1_u128_accum_mul(&c, a1*2, a2);
    VERIFY_BITS_128(&c, 118);
    t[3] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p4 */
    secp256k1_u128_accum_mul(&c, a0*2, a4);
    secp256k1_u128_accum_mul(&c, a1*2, a3);
    secp256k1_u128_accum_mul(&c, a2, a2);
    VERIFY_BITS_128(&c, 118);
    t[4] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p5 */
    secp256k1_u128_accum_mul(&c, a0*2, a5);
    secp256k1_u128_accum_mul(&c, a1*2, a4);
    secp256k1_u128_accum_mul(&c, a2*2, a3);
    VERIFY_BITS_128(&c, 118);
    t[5] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p6 */
    secp256k1_u128_accum_mul(&c, a0*2, a6);
    secp256k1_u128_accum_mul(&c, a1*2, a5);
    secp256k1_u128_accum_mul(&c, a2*2, a4);
    secp256k1_u128_accum_mul(&c, a3, a3);
    VERIFY_BITS_128(&c, 118);
    t[6] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p7 */
    secp256k1_u128_accum_mul(&c, a0*2, a7);
    secp256k1_u128_accum_mul(&c, a1*2, a6);
    secp256k1_u128_accum_mul(&c, a2*2, a5);
    secp256k1_u128_accum_mul(&c, a3*2, a4);
    VERIFY_BITS_128(&c, 118);
    t[7] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p8 */
    secp256k1_u128_accum_mul(&c, a0*2, a8);
    secp256k1_u128_accum_mul(&c, a1*2, a7);
    secp256k1_u128_accum_mul(&c, a2*2, a6);
    secp256k1_u128_accum_mul(&c, a3*2, a5);
    secp256k1_u128_accum_mul(&c, a4, a4);
    VERIFY_BITS_128(&c, 118);
    t[8] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p9 */
    secp256k1_u128_accum_mul(&c, a0*2, a9);
    secp256k1_u128_accum_mul(&c, a1*2, a8);
    secp256k1_u128_accum_mul(&c, a2*2, a7);
    secp256k1_u128_accum_mul(&c, a3*2, a6);
    secp256k1_u128_accum_mul(&c, a4*2, a5);
    VERIFY_BITS_128(&c, 118);
    t[9] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p10 */
    secp256k1_u128_accum_mul(&c, a1*2, a9);
    secp256k1_u128_accum_mul(&c, a2*2, a8);
    secp256k1_u128_accum_mul(&c, a3*2, a7);
    secp256k1_u128_accum_mul(&c, a4*2, a6);
    secp256k1_u128_accum_mul(&c, a5, a5);
    VERIFY_BITS_128(&c, 118);
    t[10] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p11 */
    secp256k1_u128_accum_mul(&c, a2*2, a9);
    secp256k1_u128_accum_mul(&c, a3*2, a8);
    secp256k1_u128_accum_mul(&c, a4*2, a7);
    secp256k1_u128_accum_mul(&c, a5*2, a6);
    VERIFY_BITS_128(&c, 118);
    t[11] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p12 */
    secp256k1_u128_accum_mul(&c, a3*2, a9);
    secp256k1_u128_accum_mul(&c, a4*2, a8);
    secp256k1_u128_accum_mul(&c, a5*2, a7);
    secp256k1_u128_accum_mul(&c, a6, a6);
    VERIFY_BITS_128(&c, 118);
    t[12] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p13 */
    secp256k1_u128_accum_mul(&c, a4*2, a9);
    secp256k1_u128_accum_mul(&c, a5*2, a8);
    secp256k1_u128_accum_mul(&c, a6*2, a7);
    VERIFY_BITS_128(&c, 118);
    t[13] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p14 */
    secp256k1_u128_accum_mul(&c, a5*2, a9);
    secp256k1_u128_accum_mul(&c, a6*2, a8);
    secp256k1_u128_accum_mul(&c, a7, a7);
    VERIFY_BITS_128(&c, 118);
    t[14] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p15 */
    secp256k1_u128_accum_mul(&c, a6*2, a9);
    secp256k1_u128_accum_mul(&c, a7*2, a8);
    VERIFY_BITS_128(&c, 118);
    t[15] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p16 */
    secp256k1_u128_accum_mul(&c, a7*2, a9);
    secp256k1_u128_accum_mul(&c, a8, a8);
    VERIFY_BITS_128(&c, 118);
    t[16] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p17 */
    secp256k1_u128_accum_mul(&c, a8*2, a9);
    VERIFY_BITS_128(&c, 118);
    t[17] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    /* p18 */
    secp256k1_u128_accum_mul(&c, a9, a9);
    VERIFY_BITS_128(&c, 118);
    t[18] = secp256k1_u128_to_u64(&c) & M; secp256k1_u128_rshift(&c, 53);
    VERIFY_BITS_128(&c, 44);
    t[19] = secp256k1_u128_to_u64(&c);

    /* Step 2: [t19 .. t10] * 2^530 = [t19 .. t10] * 2^9 (mod p). */
    d = t[0] + (t[10] << 9);
    VERIFY_BITS(d, 63);
    r[0] = d & M; d >>= 53;
    d += t[1] + (t[11] << 9);
    VERIFY_BITS(d, 63);
    r[1] = d & M; d >>= 53;
    d += t[2] + (t[12] << 9);
    VERIFY_BITS(d, 63);
    r[2] = d & M; d >>= 53;
    d += t[3] + (t[13] << 9);
    VERIFY_BITS(d, 63);
    r[3] = d & M; d >>= 53;
    d += t[4] + (t[14] << 9);
    VERIFY_BITS(d, 63);
    r[4] = d & M; d >>= 53;
    d += t[5] + (t[15] << 9);
    VERIFY_BITS(d, 63);
    r[5] = d & M; d >>= 53;
    d += t[6] + (t[16] << 9);
    VERIFY_BITS(d, 63);
    r[6] = d & M; d >>= 53;
    d += t[7] + (t[17] << 9);
    VERIFY_BITS(d, 63);
    r[7] = d & M; d >>= 53;
    d += t[8] + (t[18] << 9);
    VERIFY_BITS(d, 63);
    r[8] = d & M; d >>= 53;
    d += t[9] + (t[19] << 9);
    VERIFY_BITS(d, 63);
    r[9] = d & M; d >>= 53;
    VERIFY_BITS(d, 1);

    /* Step 3: x collects everything from bit 521 upwards, which is the part of
     * r[9] above bit 44 and the carry out of r[9]. x * 2^521 = x (mod p). */
    x = (r[9] >> 44) | (d << 9);
    VERIFY_BITS(x, 10);
    r[9] &= M >> 9;
    r[0] += x;
    r[1] += r[0] >> 53; r[0] &= M;

    VERIFY_BITS(r[0], 53);
    VERIFY_CHECK(r[1] <= M + 1);
    VERIFY_BITS(r[2], 53);
    VERIFY_BITS(r[3], 53);
    VERIFY_BITS(r[4], 53);
    VERIFY_BITS(r[5], 53);
    VERIFY_BITS(r[6], 53);
    VERIFY_BITS(r[7], 53);
    VERIFY_BITS(r[8], 53);
    VERIFY_BITS(r[9], 44);
}

#endif /* SECP256K1_FIELD_INNER10X53_IMPL_H */
