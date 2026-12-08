/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_HASH_P521_H
#define SECP256K1_HASH_P521_H

#include <stdlib.h>
#include <stdint.h>

#include "hash.h"

/* SHA-512, HMAC-SHA-512 and the RFC 6979 generator built on it. The functions
 * mirror the SHA-256 ones in hash.h. They take the same hash_ctx argument and
 * ignore it, because the compression function of SHA-512 cannot be replaced. */

typedef struct {
    uint64_t s[8];
    unsigned char buf[128];
    uint64_t bytes;
} secp256k1_sha512;

static void secp256k1_sha512_initialize(secp256k1_sha512 *hash);
static void secp256k1_sha512_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, const unsigned char *data, size_t size);
static void secp256k1_sha512_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, unsigned char *out64);
/* Finalizes to 66 bytes, the length of a scalar and of a field element of
 * secp521r1. With m for everything that was written, the output is
 * SHA512(m || 0x00) followed by the first two bytes of SHA512(m || 0x01), with
 * the first 7 bits cleared.
 *
 * Read as a number the output is below 2^521. The chance that it is not below
 * the group order is less than 2^-262, and reduced modulo the group order it
 * differs from a uniform scalar by less than 2^-262, so it can become a secret
 * nonce. A SHA-512 digest alone cannot: it would leave the top 9 bits of every
 * nonce at zero, and a lattice attack recovers the key from enough signatures
 * with such nonces. */
static void secp256k1_sha512_finalize66(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, unsigned char *out66);
/* Initializes a sha512 struct and writes the 128 byte string
 * SHA512(tag)||SHA512(tag) into it. */
static void secp256k1_sha512_initialize_tagged(const secp256k1_hash_ctx *hash_ctx, secp256k1_sha512 *hash, const unsigned char *tag, size_t taglen);
static void secp256k1_sha512_clear(secp256k1_sha512 *hash);

typedef struct {
    secp256k1_sha512 inner, outer;
} secp256k1_hmac_sha512;

static void secp256k1_hmac_sha512_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, const unsigned char *key, size_t size);
static void secp256k1_hmac_sha512_write(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, const unsigned char *data, size_t size);
static void secp256k1_hmac_sha512_finalize(const secp256k1_hash_ctx *hash_ctx, secp256k1_hmac_sha512 *hash, unsigned char *out64);
static void secp256k1_hmac_sha512_clear(secp256k1_hmac_sha512 *hash);

typedef struct {
    unsigned char v[64];
    unsigned char k[64];
    int retry;
} secp256k1_rfc6979_hmac_sha512;

static void secp256k1_rfc6979_hmac_sha512_initialize(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha512 *rng, const unsigned char *key, size_t keylen);
static void secp256k1_rfc6979_hmac_sha512_generate(const secp256k1_hash_ctx *hash_ctx, secp256k1_rfc6979_hmac_sha512 *rng, unsigned char *out, size_t outlen);
static void secp256k1_rfc6979_hmac_sha512_finalize(secp256k1_rfc6979_hmac_sha512 *rng);
static void secp256k1_rfc6979_hmac_sha512_clear(secp256k1_rfc6979_hmac_sha512 *rng);

#endif /* SECP256K1_HASH_P521_H */
