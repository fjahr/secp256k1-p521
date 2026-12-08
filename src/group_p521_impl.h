/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_GROUP_P521_IMPL_H
#define SECP256K1_GROUP_P521_IMPL_H

/* The generator and the curve constants of secp521r1. group_impl.h includes
 * this file in place of the definitions for secp256k1. */

/** Generator of secp521r1, as SEC 2 gives it. */
#define SECP256K1_G SECP256K1_GE_CONST17(\
    0x000000c6,\
    0x858e06b7, 0x0404e9cd, 0x9e3ecb66, 0x2395b442,\
    0x9c648139, 0x053fb521, 0xf828af60, 0x6b4d3dba,\
    0xa14b5e77, 0xefe75928, 0xfe1dc127, 0xa2ffa8de,\
    0x3348b3c1, 0x856a429b, 0xf97e7e31, 0xc2e5bd66,\
    0x00000118,\
    0x39296a78, 0x9a3bc004, 0x5c8a5fb4, 0x2c7d1bd9,\
    0x98f54449, 0x579b4468, 0x17afbd17, 0x273e662c,\
    0x97ee7299, 0x5ef42640, 0xc550b901, 0x3fad0761,\
    0x353c7086, 0xa272c240, 0x88be9476, 0x9fd16650\
)

#if defined(EXHAUSTIVE_TEST_ORDER)
#  error "The exhaustive tests are not implemented for this curve yet"
#else

static const secp256k1_ge secp256k1_ge_const_g = SECP256K1_G;

/** The constant b of the curve equation y^2 = x^3 - 3*x + b. */
static const secp256k1_fe secp256k1_const_b = SECP256K1_FE_CONST17(
    0x00000051,
    0x953eb961, 0x8e1c9a1f, 0x929a21a0, 0xb68540ee,
    0xa2da725b, 0x99b315f3, 0xb8b48991, 0x8ef109e1,
    0x56193951, 0xec7e937b, 0x1652c0bd, 0x3bb1bf07,
    0x3573df88, 0x3d2c34f1, 0xef451fd4, 0x6b503f00
);

#endif

/** -3, the coefficient a of the curve equation. */
static const secp256k1_fe secp256k1_const_minus_three = SECP256K1_FE_CONST17(
    0x000001ff,
    0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
    0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
    0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff,
    0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffc
);

/** Set r to x^3 - 3*x + b, the right hand side of the curve equation.
 *  x has a magnitude of at most 8. r gets magnitude 2 and can be x. */
static void secp256k1_ge_curve_rhs(secp256k1_fe *r, const secp256k1_fe *x) {
    secp256k1_fe t;
    secp256k1_fe_sqr(&t, x);                             /* t = x^2 (1) */
    secp256k1_fe_add(&t, &secp256k1_const_minus_three);  /* t = x^2 - 3 (2) */
    secp256k1_fe_mul(r, x, &t);                          /* r = x^3 - 3*x (1) */
    secp256k1_fe_add(r, &secp256k1_const_b);             /* r = x^3 - 3*x + b (2) */
}

#endif /* SECP256K1_GROUP_P521_IMPL_H */
