/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_TESTS_P521_IMPL_H
#define SECP256K1_TESTS_P521_IMPL_H

/* Unit tests for the 521-bit curve that have no shared code with a secp256k1
 * test. tests.c includes this file in place of its own test_fe_mul. */

/* Takes the place of test_fe_mul in tests.c. Checks a field multiplication or
 * squaring against a schoolbook multiplication on bytes and a reduction that
 * uses nothing but 2^521 = 1 (mod p). */
static void test_fe_mul(const secp256k1_fe* a, const secp256k1_fe* b, int use_sqr) {
    secp256k1_fe c, an, bn;
    /* The inputs and the result of the field code, big endian. */
    unsigned char a66[66], b66[66], c66[66];
    /* First the columns of the schoolbook product, then its bytes. Little endian. */
    uint32_t col[133];
    /* The reduced product before and after adding 1, little endian. */
    unsigned char r[66], s[66];
    uint32_t carry;
    int i, j;

    c = *a;
    if (use_sqr) {
        secp256k1_fe_sqr(&c, &c);
    } else {
        secp256k1_fe_mul(&c, &c, b);
    }
    an = *a;
    bn = *b;
    secp256k1_fe_normalize_var(&c);
    secp256k1_fe_normalize_var(&an);
    secp256k1_fe_normalize_var(&bn);
    secp256k1_fe_get_b32(a66, &an);
    secp256k1_fe_get_b32(b66, &bn);
    secp256k1_fe_get_b32(c66, &c);

    memset(col, 0, sizeof(col));
    for (i = 0; i < 66; i++) {
        for (j = 0; j < 66; j++) {
            col[i + j] += (uint32_t)a66[65 - i] * b66[65 - j];
        }
    }
    carry = 0;
    for (i = 0; i < 132; i++) {
        carry += col[i];
        col[i] = carry & 0xFF;
        carry >>= 8;
    }
    CHECK(carry == 0);
    /* r = low 521 bits + the bits from bit 521 on. Bit 521 is bit 1 of byte 65. */
    for (i = 0; i < 66; i++) {
        carry += (i < 65 ? col[i] : (col[65] & 1)) + (((col[65 + i] >> 1) | (col[66 + i] << 7)) & 0xFF);
        r[i] = carry & 0xFF;
        carry >>= 8;
    }
    CHECK(carry == 0);
    /* The sum can reach bit 521 again, and folding that in can do so once more. */
    for (j = 0; j < 2; j++) {
        carry = r[65] >> 1;
        r[65] &= 1;
        for (i = 0; i < 66; i++) {
            carry += r[i];
            r[i] = carry & 0xFF;
            carry >>= 8;
        }
    }
    CHECK(r[65] >> 1 == 0);
    /* r >= p exactly if r + 1 reaches 2^521, and then r - p = r + 1 - 2^521. */
    carry = 1;
    for (i = 0; i < 66; i++) {
        carry += r[i];
        s[i] = carry & 0xFF;
        carry >>= 8;
    }
    carry = s[65] >> 1;
    s[65] &= 1;
    for (i = 0; i < 66; i++) {
        CHECK(c66[65 - i] == (carry ? s[i] : r[i]));
    }
}

/* Checks key creation, signing and verification against known answers. */
static void run_ecdsa_p521_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_p521_ecdsa_kat); i++) {
        secp256k1_pubkey pubkey;
        secp256k1_ecdsa_signature sig;
        unsigned char buf[133];
        size_t len = sizeof(buf);

        CHECK(secp256k1_ec_pubkey_create(CTX, &pubkey, secp256k1_tests_p521_ecdsa_kat[i].seckey) == 1);
        CHECK(secp256k1_ec_pubkey_serialize(CTX, buf, &len, &pubkey, SECP256K1_EC_UNCOMPRESSED) == 1);
        CHECK(len == sizeof(buf));
        CHECK(memcmp(buf, secp256k1_tests_p521_ecdsa_kat[i].pubkey, len) == 0);
        CHECK(secp256k1_ecdsa_sign(CTX, &sig, secp256k1_tests_p521_ecdsa_kat[i].msg, secp256k1_tests_p521_ecdsa_kat[i].seckey, NULL, NULL) == 1);
        CHECK(secp256k1_ecdsa_signature_serialize_compact(CTX, buf, &sig) == 1);
        CHECK(memcmp(buf, secp256k1_tests_p521_ecdsa_kat[i].sig, 132) == 0);
        CHECK(secp256k1_ecdsa_verify(CTX, &sig, secp256k1_tests_p521_ecdsa_kat[i].msg, &pubkey) == 1);
    }
}

/* A DER signature of this curve has a sequence length of one byte below 128 and
 * of two bytes from 128 on. Checks both forms around that boundary. */
static void run_ecdsa_p521_der_lengths(void) {
    /* The byte lengths of r and s as DER integers, and the expected total length. */
    static const struct {
        size_t rlen, slen, derlen;
    } cases[] = {
        {1, 1, 8}, {66, 57, 129}, {57, 66, 129}, {66, 58, 131}, {58, 66, 131}, {65, 65, 137}, {66, 66, 139}
    };
    size_t i;
    int pad;
    /* A DER integer of 66 bytes is either a number of 521 bits, or a number of 520 bits with a
     * zero byte in front. Both are tried. */
    for (pad = 0; pad < 2; pad++) {
        for (i = 0; i < ARRAY_SIZE(cases); i++) {
            const size_t rlen = cases[i].rlen, slen = cases[i].slen, derlen = cases[i].derlen;
            unsigned char compact[132] = {0};
            unsigned char der[139], der2[140];
            secp256k1_ecdsa_signature sig, sig2;
            size_t len, hdr;

            /* Shorter integers start with the byte 0x40. */
            if (rlen == 66) {
                compact[pad] = pad ? 0x80 : 0x01;
            } else {
                compact[66 - rlen] = 0x40;
            }
            if (slen == 66) {
                compact[66 + pad] = pad ? 0x80 : 0x01;
            } else {
                compact[66 + 66 - slen] = 0x40;
            }
            compact[65] |= 1;
            compact[131] |= 1;
            CHECK(secp256k1_ecdsa_signature_parse_compact(CTX, &sig, compact) == 1);

            /* A buffer that is one byte short reports the length. */
            len = derlen - 1;
            CHECK(secp256k1_ecdsa_signature_serialize_der(CTX, der, &len, &sig) == 0);
            CHECK(len == derlen);
            CHECK(secp256k1_ecdsa_signature_serialize_der(CTX, der, &len, &sig) == 1);
            CHECK(len == derlen);
            hdr = derlen - 4 - rlen - slen;
            CHECK(hdr == (4 + rlen + slen >= 128 ? 3u : 2u));
            CHECK(der[0] == 0x30);
            if (hdr == 3) {
                CHECK(der[1] == 0x81);
            }
            CHECK(der[hdr - 1] == 4 + rlen + slen);
            CHECK(der[hdr] == 0x02 && der[hdr + 1] == rlen);
            CHECK(der[hdr + 2 + rlen] == 0x02 && der[hdr + 3 + rlen] == slen);
            CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der, len) == 1);
            CHECK(memcmp(&sig, &sig2, sizeof(sig)) == 0);

            /* The other form of the sequence length is not DER. */
            if (hdr == 2) {
                der2[0] = 0x30;
                der2[1] = 0x81;
                memcpy(der2 + 2, der + 1, len - 1);
                CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der2, len + 1) == 0);
            } else {
                der2[0] = 0x30;
                memcpy(der2 + 1, der + 2, len - 2);
                CHECK(secp256k1_ecdsa_signature_parse_der(CTX, &sig2, der2, len - 1) == 0);
            }
        }
    }
}

/* Checks the verification against the Wycheproof vectors of secp521r1 with
 * SHA-512. The vectors accept both signs of s, so the signature is normalized
 * before the verification, which only accepts the lower one. */
static void run_ecdsa_p521_wycheproof(void) {
    #include "wycheproof/ecdsa_secp521r1_sha512_test.h"

    int t;
    const secp256k1_hash_ctx *hash_ctx = &CTX->hash_ctx;
    for (t = 0; t < SECP256K1_ECDSA_WYCHEPROOF_NUMBER_TESTVECTORS; t++) {
        secp256k1_ecdsa_signature signature;
        secp256k1_sha512 hasher;
        secp256k1_pubkey pubkey;
        const unsigned char *msg, *sig, *pk;
        /* The hash of the message is the number that SHA-512 returns. */
        unsigned char out[66] = {0};
        int actual_verify = 0;

        memset(&pubkey, 0, sizeof(pubkey));
        pk = &wycheproof_ecdsa_public_keys[testvectors[t].pk_offset];
        CHECK(secp256k1_ec_pubkey_parse(CTX, &pubkey, pk, 133) == 1);

        secp256k1_sha512_initialize(&hasher);
        msg = &wycheproof_ecdsa_messages[testvectors[t].msg_offset];
        secp256k1_sha512_write(hash_ctx, &hasher, msg, testvectors[t].msg_len);
        secp256k1_sha512_finalize(hash_ctx, &hasher, out + 2);

        sig = &wycheproof_ecdsa_signatures[testvectors[t].sig_offset];
        if (secp256k1_ecdsa_signature_parse_der(CTX, &signature, sig, testvectors[t].sig_len) == 1) {
            secp256k1_ecdsa_signature_normalize(CTX, &signature, &signature);
            actual_verify = secp256k1_ecdsa_verify(CTX, &signature, out, &pubkey);
        }
        CHECK(testvectors[t].expected_verify == actual_verify);
    }
}

#ifdef ENABLE_MODULE_ECDH
/* Checks ECDH with the default hash function against known answers. */
static void test_ecdh_p521_known_answers(void) {
    size_t i;
    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_p521_ecdh_kat); i++) {
        secp256k1_pubkey pubkey;
        unsigned char secret[32];

        CHECK(secp256k1_ec_pubkey_parse(CTX, &pubkey, secp256k1_tests_p521_ecdh_kat[i].pubkey, sizeof(secp256k1_tests_p521_ecdh_kat[i].pubkey)) == 1);
        CHECK(secp256k1_ecdh(CTX, secret, &pubkey, secp256k1_tests_p521_ecdh_kat[i].seckey, NULL, NULL) == 1);
        CHECK(memcmp(secret, secp256k1_tests_p521_ecdh_kat[i].secret, sizeof(secret)) == 0);
    }
}
#endif

/* Checks inversions that need more divsteps than 19 of the 21 rounds of the
 * inversion in constant time provide. No input is known that needs the last
 * round. */
static void run_inverse_p521_known_answers(void) {
    static const secp256k1_fe fe_case[2] = SECP256K1_TESTS_P521_INVERSE_FE_CASE;
    static const secp256k1_scalar scalar_case[2] = SECP256K1_TESTS_P521_INVERSE_SCALAR_CASE;
    secp256k1_fe fe;
    secp256k1_scalar scalar;
    int i;

    for (i = 0; i < 2; i++) {
        secp256k1_fe_inv(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_fe_inv_var(&fe, &fe_case[i]);
        CHECK(fe_equal(&fe, &fe_case[1 - i]));
        secp256k1_scalar_inverse(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
        secp256k1_scalar_inverse_var(&scalar, &scalar_case[i]);
        CHECK(secp256k1_scalar_eq(&scalar, &scalar_case[1 - i]));
    }
}

/* Converts a number of 66 big-endian bytes to signed62 notation. */
static void bytes66_to_signed62(secp256k1_modinv64_signed62 *out, const unsigned char *in) {
    int i;
    memset(out->v, 0, sizeof(out->v));
    for (i = 0; i < 528; i++) {
        out->v[i / 62] |= (int64_t)((in[65 - i / 8] >> (i % 8)) & 1) << (i % 62);
    }
}

/* Checks the modular inversion with moduli of up to 521 bits. run_modinv_tests
 * stops at 256 bits, where the four highest limbs of a modulus are zero. */
static void run_modinv_p521_tests(void) {
    static const int64_t M62 = (int64_t)(UINT64_MAX >> 2);
    size_t i;

    for (i = 0; i < ARRAY_SIZE(secp256k1_tests_p521_modinv); i++) {
        secp256k1_modinv64_signed62 x, inverse, out;
        secp256k1_modinv64_modinfo m;
        int round, var, j;

        bytes66_to_signed62(&x, secp256k1_tests_p521_modinv[i].x);
        bytes66_to_signed62(&inverse, secp256k1_tests_p521_modinv[i].inverse);
        bytes66_to_signed62(&m.modulus, secp256k1_tests_p521_modinv[i].modulus);
        m.modulus_inv62 = modinv2p64(m.modulus.v[0]) & M62;

        for (round = 0; round < 4; round++) {
            for (var = 0; var < 2; var++) {
                out = x;
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 9; j++) CHECK(out.v[j] == inverse.v[j]);
                (var ? secp256k1_modinv64_var : secp256k1_modinv64)(&out, &m);
                for (j = 0; j < 9; j++) CHECK(out.v[j] == x.v[j]);
            }
            /* Change the sign of limbs of the modulus without changing its value. */
            for (j = 0; j < 16; j++) {
                int pos = testrand_int(8);
                if (m.modulus.v[pos] > 0 && m.modulus.v[pos + 1] <= M62) {
                    m.modulus.v[pos] -= (M62 + 1);
                    m.modulus.v[pos + 1] += 1;
                } else if (m.modulus.v[pos] < 0 && m.modulus.v[pos + 1] >= -M62) {
                    m.modulus.v[pos] += (M62 + 1);
                    m.modulus.v[pos + 1] -= 1;
                }
            }
        }
    }
}

/* Checks secp256k1_tagged_sha512 against a known answer. */
static void run_tagged_sha512_api_tests(void) {
    /* SHA512(SHA512("tag") || SHA512("tag") || "msg") */
    static const unsigned char expected[64] = {
        0xf2, 0x63, 0xb0, 0xce, 0xd2, 0x4d, 0x3c, 0x7d, 0x0a, 0xb6, 0x60, 0xc8, 0x54, 0xb8, 0xf9, 0x5d,
        0x23, 0xfa, 0x1b, 0xd8, 0x3f, 0x7c, 0x83, 0x14, 0xae, 0x1e, 0x7f, 0xd5, 0xe0, 0x32, 0x6e, 0x88,
        0x57, 0x9f, 0xe5, 0xa1, 0x08, 0xf1, 0x04, 0x12, 0x7c, 0x00, 0xf6, 0x44, 0x75, 0xdb, 0x38, 0x8f,
        0xdf, 0x82, 0x3a, 0x77, 0xc7, 0x3a, 0x35, 0x49, 0x76, 0xc9, 0x39, 0x85, 0x90, 0x35, 0xef, 0x70
    };
    static const unsigned char tag[3] = {'t', 'a', 'g'};
    static const unsigned char msg[3] = {'m', 's', 'g'};
    unsigned char hash64[64];

    CHECK(secp256k1_tagged_sha512(CTX, hash64, tag, sizeof(tag), msg, sizeof(msg)) == 1);
    CHECK(memcmp(hash64, expected, sizeof(hash64)) == 0);
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, NULL, tag, sizeof(tag), msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, hash64, NULL, 0, msg, sizeof(msg)));
    CHECK_ILLEGAL(CTX, secp256k1_tagged_sha512(CTX, hash64, tag, sizeof(tag), NULL, 0));
}

#endif /* SECP256K1_TESTS_P521_IMPL_H */
