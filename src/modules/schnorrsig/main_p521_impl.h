/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SCHNORRSIG_MAIN_P521_H
#define SECP256K1_MODULE_SCHNORRSIG_MAIN_P521_H

/* The hashes of the Schnorr signature scheme for secp521r1. The scheme is
 * BIP-340 with the hash of 66 bytes that hash_p521.h builds on SHA-512 in place
 * of SHA-256, 66-byte keys and auxiliary randomness, and the tags below. It has
 * no specification yet.
 *
 * The functions keep the names that main_impl.h gives their secp256k1
 * counterparts. They hash the tag. Two tag hashes fill one SHA-512 block, so
 * midstates as in main_impl.h are possible. They are left out, because each
 * one is eight more constants to check. */

/* algo argument for nonce_function_bip340 to derive the nonce with the tagged
 * hash function of the scheme. */
static const unsigned char bip340_algo[] = {'s', 'e', 'c', 'p', '5', '2', '1', 'r', '1', '/', 'n', 'o', 'n', 'c', 'e'};

static void secp256k1_nonce_function_bip340_sha256_tagged(secp256k1_sha512 *sha) {
    secp256k1_sha512_initialize_tagged(NULL, sha, bip340_algo, sizeof(bip340_algo));
}

static void secp256k1_nonce_function_bip340_sha256_tagged_aux(secp256k1_sha512 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '5', '2', '1', 'r', '1', '/', 'a', 'u', 'x'};
    secp256k1_sha512_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

static void secp256k1_schnorrsig_sha256_tagged(secp256k1_sha512 *sha) {
    static const unsigned char tag[] = {'s', 'e', 'c', 'p', '5', '2', '1', 'r', '1', '/', 'c', 'h', 'a', 'l', 'l', 'e', 'n', 'g', 'e'};
    secp256k1_sha512_initialize_tagged(NULL, sha, tag, sizeof(tag));
}

/* TaggedHash("secp521r1/aux", 0x0000...00) for 66 zero bytes. */
#define SECP256K1_SCHNORRSIG_P521_ZERO_MASK { \
    0x01, 0xff, 0x95, 0x04, 0x4e, 0x50, 0x7b, 0x8d, \
    0x17, 0xc3, 0x8c, 0xcb, 0xd3, 0xcf, 0xf5, 0x7e, \
    0x2a, 0x13, 0xaf, 0x74, 0x9c, 0x43, 0x58, 0x8e, \
    0x86, 0xef, 0x3e, 0x60, 0x92, 0x8b, 0x9e, 0x05, \
    0xf1, 0xe9, 0x5d, 0xcc, 0x48, 0x23, 0x2a, 0x66, \
    0x8e, 0x82, 0x5a, 0xbd, 0x16, 0xbd, 0xc4, 0xbc, \
    0x19, 0x4c, 0x5d, 0x98, 0x49, 0x07, 0xd3, 0xf7, \
    0xdf, 0xa2, 0xdd, 0xa3, 0x5c, 0x65, 0x6a, 0x7d, \
    0xf0, 0x33 \
}

#endif /* SECP256K1_MODULE_SCHNORRSIG_MAIN_P521_H */
