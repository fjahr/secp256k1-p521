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

#endif /* SECP256K1_TESTS_P521_IMPL_H */
