/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP256K1_MODULE_SILENTPAYMENTS_MAIN_P521_H
#define SECP256K1_MODULE_SILENTPAYMENTS_MAIN_P521_H

/* The tagged hashes of Silent Payments for secp521r1. The scheme is BIP 352
 * with the hash of 66 bytes that hash_p521.h builds on SHA-512 in place of
 * SHA-256, 66-byte scalars and hashes, 67-byte public keys and the tags below.
 * The outpoint keeps the 36 bytes that it has in a Bitcoin transaction. No
 * specification exists for this variant.
 *
 * The functions keep the names of their secp256k1 counterparts in
 * main_impl.h. They hash the tag and have no midstates, for the reason that
 * ../schnorrsig/main_p521_impl.h gives. */

static void secp256k1_silentpayments_sha256_init_inputs(secp256k1_sha512 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'p', '5', '2', '1', '/', 'I', 'n', 'p', 'u', 't', 's'};
    secp256k1_sha512_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_silentpayments_sha256_init_sharedsecret(secp256k1_sha512 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'p', '5', '2', '1', '/', 'S', 'h', 'a', 'r', 'e', 'd', 'S', 'e', 'c', 'r', 'e', 't'};
    secp256k1_sha512_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

static void secp256k1_silentpayments_sha256_init_label(secp256k1_sha512 *hash) {
    static const unsigned char tag[] = {'B', 'I', 'P', '0', '3', '5', '2', '-', 'p', '5', '2', '1', '/', 'L', 'a', 'b', 'e', 'l'};
    secp256k1_sha512_initialize_tagged(NULL, hash, tag, sizeof(tag));
}

#endif /* SECP256K1_MODULE_SILENTPAYMENTS_MAIN_P521_H */
