#!/usr/bin/env python3
# Distributed under the MIT software license, see the accompanying
# file COPYING or https://www.opensource.org/licenses/mit-license.php.
"""Generate the constants that the unit tests use for secp521r1.

They take the place of the secp256k1 constants in src/tests.c. All values are
computed with Python integers and hashlib, so they do not depend on the C
code in any way. The output is deterministic.

Usage: tests_vectors_p521_generate.py > src/tests_vectors_p521.h
"""

import hashlib
import hmac
import textwrap

from tests_arith_generate import CURVES, Rng, pt_add, pt_mul

BITS = 521
CURVE = CURVES[BITS]
P, N, A, B, G = (CURVE[k] for k in ("p", "n", "a", "b", "g"))
NBYTES = 66

assert P % 4 == 3 and A == -3 and P.bit_length() == BITS and N.bit_length() == BITS

# The key pair and the signatures with SHA-512 of RFC 6979 A.2.7, as k, r and s.
RFC6979_KEY = int("00FAD06DAA62BA3B25D2FB40133DA757205DE67F5BB0018FEE8C86E1B68C7E75"
                  "CAA896EB32F1F47C70855836A6D16FCC1466F6D8FBEC67DB89EC0C08B0E996B8"
                  "3538", 16)
RFC6979_PUBKEY = (int("01894550D0785932E00EAA23B694F213F8C3121F86DC97A04E5A7167DB4E5BCD"
                      "371123D46E45DB6B5D5370A7F20FB633155D38FFA16D2BD761DCAC474B9A2F50"
                      "23A4", 16),
                  int("00493101C962CD4D2FDDF782285E64584139C2F91B47F87FF82354D6630F746A"
                      "28A0DB25741B5B34A828008B22ACC23F924FAAFBD4D33F81EA66956DFEAA2BFD"
                      "FCF5", 16))
RFC6979_SIGS = [
    (b"sample", int("01DAE2EA071F8110DC26882D4D5EAE0621A3256FC8847FB9022E2B7D28E6F101"
                    "98B1574FDD03A9053C08A1854A168AA5A57470EC97DD5CE090124EF52A2F7ECB"
                    "FFD3", 16),
     int("00C328FAFCBD79DD77850370C46325D987CB525569FB63C5D3BC53950E6D4C5F"
         "174E25A1EE9017B5D450606ADD152B534931D7D4E8455CC91F9B15BF05EC36E3"
         "77FA", 16),
     int("00617CCE7CF5064806C467F678D3B4080D6F1CC50AF26CA209417308281B68AF"
         "282623EAA63E5B5C0723D8B8C37FF0777B1A20F8CCB1DCCC43997F1EE0E44DA4"
         "A67A", 16)),
    (b"test", int("016200813020EC986863BEDFC1B121F605C1215645018AEA1A7B215A564DE9EB"
                  "1B38A67AA1128B80CE391C4FB71187654AAA3431027BFC7F395766CA988C964D"
                  "C56D", 16),
     int("013E99020ABF5CEE7525D16B69B229652AB6BDF2AFFCAEF38773B4B7D08725F1"
         "0CDB93482FDCC54EDCEE91ECA4166B2A7C6265EF0CE2BD7051B7CEF945BABD47"
         "EE6D", 16),
     int("01FBD0013C674AA79CB39849527916CE301C66EA7CE8B80682786AD60F98F7E7"
         "8A19CA69EFF5C57400E3B3A0AD66CE0978214D13BAF4E9AC60752F7B155E2DE4"
         "DCE3", 16)),
]


def b66(v):
    return v.to_bytes(NBYTES, "big")


def neg(pt):
    return pt[0], -pt[1] % P


def rhs(x):
    """The right hand side of the curve equation."""
    return (x**3 + A * x + B) % P


def fe_sqrt(a):
    """A square root of a, or None."""
    r = pow(a, (P + 1) // 4, P)
    return r if r * r % P == a % P else None


def lift_x(x):
    """The point with the given x and an even y, or None."""
    y = fe_sqrt(rhs(x))
    if y is None:
        return None
    return (x, y) if y % 2 == 0 else (x, P - y)


def poly_mulmod(f, g, c):
    """f * g modulo x^3 + A*x + c, for polynomials of degree at most 2 as lists of coefficients."""
    t = [0] * 5
    for i, fi in enumerate(f):
        for j, gj in enumerate(g):
            t[i + j] = (t[i + j] + fi * gj) % P
    # x^3 = -A*x - c and x^4 = -A*x^2 - c*x.
    t[2] = (t[2] - A * t[4]) % P
    t[1] = (t[1] - c * t[4] - A * t[3]) % P
    t[0] = (t[0] - c * t[3]) % P
    return t[:3]


def poly_powmod(f, e, c):
    r = [1, 0, 0]
    for bit in bin(e)[2:]:
        r = poly_mulmod(r, r, c)
        if bit == "1":
            r = poly_mulmod(r, f, c)
    return r


def poly_trim(h):
    while h and h[-1] == 0:
        h = h[:-1]
    return h


def poly_divmod(f, g):
    """Quotient and remainder of f by g, as lists of coefficients, lowest first."""
    f, g = poly_trim(list(f)), poly_trim(list(g))
    inv = pow(g[-1], -1, P)
    quot = [0] * max(len(f) - len(g) + 1, 0)
    while len(f) >= len(g):
        q = f[-1] * inv % P
        s = len(f) - len(g)
        quot[s] = q
        f = poly_trim([(fi - q * g[i - s]) % P if i >= s else fi for i, fi in enumerate(f)][:-1])
    return quot, f


def poly_gcd(f, g):
    """The monic gcd of two polynomials."""
    f, g = poly_trim(list(f)), poly_trim(list(g))
    while g:
        f, g = g, poly_divmod(f, g)[1]
    inv = pow(f[-1], -1, P)
    return [fi * inv % P for fi in f]


def xs_with_y(y):
    """All x for which (x, y) is on the curve, sorted. These are the roots of x^3 + A*x + B - y^2."""
    c = (B - y * y) % P
    cubic = [c, A % P, 0, 1]
    # The roots of the cubic are the roots of its gcd with x^p - x.
    xp = poly_powmod([0, 1, 0], P, c)
    todo = [poly_gcd(cubic, [xp[0], (xp[1] - 1) % P, xp[2]])]
    roots = []
    shift = 1
    while todo:
        h = todo.pop()
        if len(h) == 1:
            continue
        if len(h) == 2:
            roots.append(-h[0] % P)
            continue
        # Split h with its gcd with (x + shift)^((p-1)/2) - 1.
        e = poly_powmod([shift, 1, 0], (P - 1) // 2, c)
        d = poly_gcd(h, [(e[0] - 1) % P, e[1], e[2]])
        shift += 1
        if len(d) == 1 or len(d) == len(h):
            todo.append(h)
            continue
        quot, rem = poly_divmod(h, d)
        assert not rem
        todo += [d, quot]
    assert all((x**3 + A * x + c) % P == 0 for x in roots) and len(set(roots)) == len(roots)
    return sorted(roots)


def mul(k, pt):
    return pt_mul(P, A, k % N, pt)


def add(p1, p2):
    return pt_add(P, A, p1, p2)


def compressed(pt):
    return bytes([2 + (pt[1] & 1)]) + b66(pt[0])


def uncompressed(pt):
    return b"\x04" + b66(pt[0]) + b66(pt[1])


class FixedBase:
    """x*G with a table of j * 16^i * G, to make the hashes below cheap."""

    def __init__(self):
        self.table = []
        base = G
        for _ in range(4 * NBYTES // 2):
            row = [None]
            for _ in range(15):
                row.append(add(row[-1], base))
            self.table.append(row)
            base = add(row[15], base)

    def __call__(self, k):
        acc = None
        i = 0
        while k:
            acc = add(acc, self.table[i][k & 15])
            k >>= 4
            i += 1
        return acc


MUL_G = FixedBase()
MUSIG_G = MUL_G


def hash66(data):
    """Mirror of secp256k1_sha512_finalize66 in src/hash_p521_impl.h."""
    out = hashlib.sha512(data + b"\x00").digest() + hashlib.sha512(data + b"\x01").digest()[:2]
    return bytes([out[0] & 1]) + out[1:]


def accumulate(h, pt):
    """Mirror of test_ecmult_accumulate in src/tests.c."""
    h.update(b"\x00" if pt is None else uncompressed(pt))


def ecmult_hash_sha(prefix, iters):
    """Mirror of test_ecmult_constants_sha, with the 66-byte hash deriving the scalars."""
    h = hashlib.sha256()
    for k in (0, 1, N - 1):
        accumulate(h, MUL_G(k))
    for i in range(iters):
        key = hash66(prefix.to_bytes(4, "little") + i.to_bytes(2, "little"))
        accumulate(h, MUL_G(int.from_bytes(key, "big") % N))
    return h.digest()


def ecmult_hash_2bit():
    """Mirror of test_ecmult_constants_2bit."""
    h = hashlib.sha256()
    for i in range(37):
        accumulate(h, MUL_G(i))
        accumulate(h, MUL_G(-i % N))
    pts = [MUL_G(j) for j in range(1, 256, 2)]
    for _ in range(BITS):
        for pt in pts:
            accumulate(h, pt)
        pts = [add(pt, pt) for pt in pts]
    return h.digest()


def rfc6979_nonce(key, msg, counter):
    """Mirror of nonce_function_rfc6979 without extra data, with HMAC-SHA-512.

    A candidate is 66 bytes from the generator, shifted to the right by 7 bits.
    """
    def mac(k, data):
        return hmac.new(k, data, "sha512").digest()
    seed = key + msg
    v, k = b"\x01" * 64, b"\x00" * 64
    k = mac(k, v + b"\x00" + seed)
    v = mac(k, v)
    k = mac(k, v + b"\x01" + seed)
    v = mac(k, v)
    for i in range(counter + 1):
        if i > 0:
            k = mac(k, v + b"\x00")
            v = mac(k, v)
        v = mac(k, v)
        out = v
        v = mac(k, v)
        out += v[:NBYTES - 64]
    return b66(int.from_bytes(out, "big") >> (8 * NBYTES - BITS))


def ecdsa_sign(seckey, msg):
    """Mirror of secp256k1_ecdsa_sign with the default nonce function. Returns k, r and s."""
    d = int.from_bytes(seckey, "big")
    m = int.from_bytes(msg, "big") % N
    assert 0 < d < N
    counter = 0
    while True:
        k = int.from_bytes(rfc6979_nonce(seckey, b66(m), counter), "big")
        counter += 1
        if not 0 < k < N:
            continue
        r = MUL_G(k)[0] % N
        s = pow(k, -1, N) * (m + r * d) % N
        if r == 0 or s == 0:
            continue
        return k, r, s


def ecdsa_sig_bytes(seckey, msg):
    """The signature as the library returns it, with the smaller of s and n - s."""
    _, r, s = ecdsa_sign(seckey, msg)
    return b66(r) + b66(min(s, N - s))


def tagged_hash(tag, *parts):
    """The tagged hash of 66 bytes that the modules turn into scalars."""
    t = hashlib.sha512(tag).digest()
    return hash66(t + t + b"".join(parts))


def schnorr_challenge(rx, px, msg):
    return int.from_bytes(tagged_hash(b"secp521r1/challenge", b66(rx), b66(px), msg), "big") % N


def schnorr_sign(seckey, msg, aux):
    """BIP-340 signing with the hash of 66 bytes, 66-byte values and the secp521r1 tags.

    Returns the signature and whether the public key and the nonce point had an odd y.
    """
    d = int.from_bytes(seckey, "big")
    pub = MUL_G(d)
    if pub[1] & 1:
        d = N - d
    mask = tagged_hash(b"secp521r1/aux", aux if aux is not None else bytes(NBYTES))
    t = bytes(x ^ y for x, y in zip(b66(d), mask))
    k = int.from_bytes(tagged_hash(b"secp521r1/nonce", t, b66(pub[0]), msg), "big") % N
    assert k != 0
    big_r = MUL_G(k)
    if big_r[1] & 1:
        k = N - k
    e = schnorr_challenge(big_r[0], pub[0], msg)
    return b66(big_r[0]) + b66((k + e * d) % N), pub[1] & 1, big_r[1] & 1


def schnorr_verify(px, msg, sig):
    pub = lift_x(px) if px < P else None
    r, s = int.from_bytes(sig[:NBYTES], "big"), int.from_bytes(sig[NBYTES:], "big")
    if pub is None or r >= P or s >= N:
        return False
    e = schnorr_challenge(r, px, msg)
    big_r = add(MUL_G(s), mul(N - e, pub))
    return big_r is not None and big_r[1] % 2 == 0 and big_r[0] == r


def compressed_ext(pt):
    return bytes(NBYTES + 1) if pt is None else compressed(pt)


def musig_sign(seckeys, secrands, msg):
    """BIP-327 for two or more signers, with the hash of 66 bytes, 66-byte values
    and the Schnorr challenge of the scheme for secp521r1. No tweaks and no
    extra input.

    Returns the aggregate public key, the public nonces, the aggregate nonce,
    the partial signatures and the final signature.
    """
    def hash_scalar(tag, *parts):
        return int.from_bytes(tagged_hash(tag, *parts), "big") % N

    pubs = [MUSIG_G(int.from_bytes(sk, "big")) for sk in seckeys]
    pks = [compressed(pt) for pt in pubs]
    list_hash = tagged_hash(b"KeyAgg list", *pks)
    second = next((pk for pk in pks if pk != pks[0]), None)
    coefs = [1 if pk == second else hash_scalar(b"KeyAgg coefficient", list_hash, pk) for pk in pks]
    agg = None
    for a, pt in zip(coefs, pubs):
        agg = add(agg, mul(a, pt))
    agg_x = b66(agg[0])

    secnonces, pubnonces = [], []
    for sk, pk, rand in zip(seckeys, pks, secrands):
        mask = tagged_hash(b"MuSig/aux", rand)
        seed = bytes(x ^ y for x, y in zip(sk, mask))
        common = (seed + bytes([len(pk)]) + pk + bytes([len(agg_x)]) + agg_x +
                  b"\x01" + len(msg).to_bytes(8, "big") + msg + (0).to_bytes(4, "big"))
        ks = [hash_scalar(b"MuSig/nonce", common, bytes([i])) for i in (0, 1)]
        assert all(ks)
        secnonces.append(ks)
        pubnonces.append(compressed(MUSIG_G(ks[0])) + compressed(MUSIG_G(ks[1])))
    r1 = r2 = None
    for ks in secnonces:
        r1, r2 = add(r1, MUSIG_G(ks[0])), add(r2, MUSIG_G(ks[1]))
    aggnonce = compressed_ext(r1) + compressed_ext(r2)
    b = hash_scalar(b"MuSig/noncecoef", aggnonce, agg_x, msg)
    big_r = add(r1, mul(b, r2))
    assert big_r is not None
    e = schnorr_challenge(big_r[0], agg[0], msg)
    partials = []
    for sk, a, ks in zip(seckeys, coefs, secnonces):
        k1, k2 = ks if big_r[1] % 2 == 0 else (N - ks[0], N - ks[1])
        d = int.from_bytes(sk, "big")
        if agg[1] & 1:
            d = N - d
        partials.append((k1 + b * k2 + e * a * d) % N)
    sig = b66(big_r[0]) + b66(sum(partials) % N)
    assert schnorr_verify(agg[0], msg, sig)
    return agg_x, pubnonces, aggnonce, [b66(s) for s in partials], sig, agg[1] & 1, big_r[1] & 1


# Output helpers.

def words(v):
    """17 words of 32 bits, the top word in a row of its own."""
    w = ["0x%08xUL" % ((v >> (32 * i)) & 0xFFFFFFFF) for i in range(16, -1, -1)]
    return [w[0]] + [", ".join(w[i:i + 4]) for i in (1, 5, 9, 13)]


def const(macro, *values):
    rows = [row for v in values for row in words(v)]
    return [macro + "("] + ["    " + row + ("," if i + 1 < len(rows) else "") for i, row in enumerate(rows)] + [")"]


def fe(v):
    return const("SECP256K1_FE_CONST17", v)


def scalar(v):
    return const("SECP256K1_SCALAR_CONST17", v)


def ge(pt):
    return const("SECP256K1_GE_CONST17", pt[0], pt[1])


def gej(pt):
    return const("SECP256K1_GEJ_CONST17", pt[0], pt[1])


def byte_rows(data, indent="    "):
    rows = [", ".join("0x%02x" % c for c in data[i:i + 16]) for i in range(0, len(data), 16)]
    return [indent + row + ("," if i + 1 < len(rows) else "") for i, row in enumerate(rows)]


def byte_array(data):
    return ["{"] + byte_rows(data) + ["}"]


def byte_table(entries):
    out = ["{"]
    for i, data in enumerate(entries):
        out += ["    {"] + byte_rows(data, "        ") + ["    }" + ("," if i + 1 < len(entries) else "")]
    return out + ["}"]


def define(name, lines, comment=None):
    print()
    if comment:
        print("/* " + "\n * ".join(textwrap.wrap(comment, 76)) + " */")
    print("#define SECP256K1_TESTS_P521_" + name + " " + " \\\n".join(lines))


def main():
    rng = Rng("secp256k1/tests/521")

    def rand_scalar():
        return 1 + rng.below(N - 1)

    def rand_point():
        return mul(rand_scalar(), G)

    def on_curve(pt):
        return (pt[1] * pt[1] - rhs(pt[0])) % P == 0

    assert on_curve(G) and mul(N, G) is None

    # The model of the signing reproduces RFC 6979 A.2.7.
    assert MUL_G(RFC6979_KEY) == RFC6979_PUBKEY
    for message, k, r, s in RFC6979_SIGS:
        digest = b"\x00\x00" + hashlib.sha512(message).digest()
        assert ecdsa_sign(b66(RFC6979_KEY), digest) == (k, r, s)

    print("/* Generated by tools/tests_vectors_p521_generate.py. Do not edit. */")
    print("#ifndef SECP256K1_TESTS_VECTORS_P521_H")
    print("#define SECP256K1_TESTS_VECTORS_P521_H")

    # Scalar and field tests.
    define("ORDER_MINUS_1", scalar(N - 1), "The group order n and its neighbors, without reduction.")
    define("ORDER", const("SECP256K1_SCALAR_CONST17", N))
    define("ORDER_PLUS_1", scalar(N + 1))
    define("SCALAR_MAX", scalar(2**544 - 1), "2^544 - 1, which is the largest value of 17 words")
    half_tests = [0, 1, N - 1, N - 2, N // 2, N // 2 + 1, 2**520, 2**520 - 1]
    lines = ["{"]
    for i, v in enumerate(half_tests):
        rows = scalar(v)
        lines += ["    " + row for row in rows[:-1]] + ["    " + rows[-1] + ("," if i + 1 < len(half_tests) else "")]
    define("SCALAR_HALF_TESTS", lines + ["}"],
           "The values of the halving test: 0, 1, -1, -2 (the largest odd value), half the group order "
           "rounded down, the same plus 1, 2^520 and 2^520 - 1.")
    define("FIELD_PRIME_MINUS_1", fe(P - 1), "p - 1")
    pattern = b"\x01\x02" + bytes(0x11 * r + c for r in range(8) for c in range(8))
    assert int.from_bytes(pattern, "big") < P
    define("CONVERT_BYTES", byte_array(pattern), "A byte pattern and the same value as field element.")
    define("CONVERT_FE", fe(int.from_bytes(pattern, "big")))
    define("CONVERT_FE_STORAGE", const("SECP256K1_FE_STORAGE_CONST17", int.from_bytes(pattern, "big")))
    all_ones = 2**(8 * NBYTES) - 1
    define("FIELD_PRIME_BYTES", byte_array(b66(P)), "p, p + 1, 1, 2^528 - 1 and (2^528 - 1) mod p")
    define("FIELD_PRIME_PLUS_1_BYTES", byte_array(b66(P + 1)))
    define("ONE_BYTES", byte_array(b66(1)))
    define("ALL_ONES_BYTES", byte_array(b66(all_ones)))
    define("ALL_ONES_REDUCED_BYTES", byte_array(b66(all_ones % P)))
    define("ALL_ONES_REDUCED_FE", fe(all_ones % P))

    # Group tests.
    while True:
        pt = rand_point()
        others = [x for x in xs_with_y(pt[1]) if x != pt[0]]
        if others:
            break
    q = (others[0], -pt[1] % P)
    assert on_curve(q) and q[0] != pt[0] and (q[1] + pt[1]) % P == 0
    define("BAD_PAIR_P", gej(pt), "A random point P among those that share their y with other points, a point Q "
           "with another x and the opposite y, and P + Q.")
    define("BAD_PAIR_Q", gej(q))
    define("BAD_PAIR_SUM", gej(add(pt, q)))

    # Ecmult tests.
    a, xn, gn = rand_point(), rand_scalar(), rand_scalar()
    define("CHAIN_A", gej(a), "A random point A, random scalars xn and gn, and the value of X in run_ecmult_chain "
           "after 20000 rounds of X = xn*X + gn*G, xn *= 0x1337, gn *= 0x7113.")
    define("CHAIN_XN", scalar(xn))
    define("CHAIN_GN", scalar(gn))
    ae, ge_ = 1, 0
    for _ in range(20000):
        ae, ge_ = ae * xn % N, (ge_ * xn + gn) % N
        xn, gn = xn * 0x1337 % N, gn * 0x7113 % N
    define("CHAIN_RESULT", gej(add(mul(ae, a), mul(ge_, G))))
    define("TWO_POW_2_POW_500", fe(pow(2, 2**500, P)), "2^(2^500) mod p")
    a, xn = rand_point(), rand_scalar()
    define("CONST_MULT_A", ge(a), "A random point A, a random scalar xn and xn*A.")
    define("CONST_MULT_XN", scalar(xn))
    define("CONST_MULT_B", ge(mul(xn, a)))
    s = rand_scalar()
    define("CONST_CHAIN_SCALAR", scalar(s), "A random scalar s and s^100 * G.")
    define("CONST_CHAIN_POINT", gej(mul(pow(s, 100, N), G)))
    define("ECMULT_HASH_1024", byte_array(ecmult_hash_sha(4808378, 1024)),
           "The hashes that the ecmult constants tests expect. The scalars come from the 66-byte hash in place of SHA-256.")
    define("ECMULT_HASH_2048", byte_array(ecmult_hash_sha(1607366309, 2048)))
    define("ECMULT_HASH_2BIT", byte_array(ecmult_hash_2bit()))

    # Public key parsing. The entries follow the order of the secp256k1 tables.
    def xy(pt):
        return b66(pt[0]) + b66(pt[1])

    while True:
        x = rng.bits(8 * NBYTES - 24) << 8
        pt = lift_x(x)
        if pt and any(y >> (8 * NBYTES - 16) == 0 and y & 0xFF == 0 for y in (pt[1], P - pt[1])):
            if not (pt[1] >> (8 * NBYTES - 16) == 0 and pt[1] & 0xFF == 0):
                pt = neg(pt)
            break
    valid = [("leading and trailing zeros in x and y", pt)]
    # The constant b of this curve is a square, so there is a point with x = 0.
    assert lift_x(0) is not None
    valid.append(("x is zero", lift_x(0)))
    x = P - 1
    while lift_x(x) is None:
        x -= 1
    valid += [("largest x, %d below p (1/2)" % (P - x), lift_x(x)), ("largest x (2/2)", neg(lift_x(x)))]
    x = 1
    while lift_x(x) is None:
        x += 1
    valid += [("smallest x after zero, which is %d (1/2)" % x, lift_x(x)), ("smallest x after zero (2/2)", neg(lift_x(x)))]
    y = P - 1
    while len(xs_with_y(y)) != 3:
        y -= 1
    valid += [("largest y with three points, %d below p (%d/3)" % (P - y, i + 1), (x, y)) for i, x in enumerate(xs_with_y(y))]
    y = 1
    while len(xs_with_y(y)) != 3:
        y += 1
    valid += [("smallest y with three points, which is %d (%d/3)" % (y, i + 1), (x, y)) for i, x in enumerate(xs_with_y(y))]
    assert len(valid) == 12 and all(on_curve(pt) for _, pt in valid)

    # y = p + k for the y of the three points above. The sum fits in 66 bytes.
    xvalid = [("valid if the y overflow is ignored, y = p + %d (%d/3)" % (y, i + 1), b66(x) + b66(P + y))
              for i, x in enumerate(xs_with_y(y))]
    while True:
        pt = rand_point()
        y1 = fe_sqrt(rhs(pt[0]) + 1)
        if y1 is not None:
            break
    xvalid.append(("x on the curve, y is a root of x^3 - 3*x + b + 1", b66(pt[0]) + b66(y1)))
    assert len(xvalid) == 4 and all(lift_x(int.from_bytes(e[:NBYTES], "big")) for _, e in xvalid)

    invalid = []
    # The smallest and the largest x that are not on the curve. The y values are roots of -(x^3 - 3*x + b).
    lo = 1
    while lift_x(lo) is not None:
        lo += 1
    hi = P - 1
    while lift_x(hi) is not None:
        hi -= 1
    for x, label in ((lo, "x is %d" % lo), (hi, "x is %d below p" % (P - hi))):
        y = fe_sqrt(-rhs(x))
        assert y is not None
        invalid += [(label + ", not on the curve, y^2 = -(x^3 - 3*x + b) (1/2)", b66(x) + b66(y)),
                    (label + " (2/2)", b66(x) + b66(P - y))]
    # x = p, which is zero modulo p, and zero is the x of a point.
    pt = lift_x(0)
    invalid += [("valid if the x overflow is ignored, x = p (1/2)", b66(P) + b66(pt[1])),
                ("valid if the x overflow is ignored (2/2)", b66(P) + b66(P - pt[1]))]
    # A valid x with the top bit of the encoding set, which is above the 521 bits of the field.
    pt = rand_point()
    invalid.append(("x of a point with bit 527 of the encoding set", b66(pt[0] | 1 << 527) + b66(pt[1])))
    assert len(invalid) == 7 and all(int.from_bytes(e[:NBYTES], "big") >= P or
                                     lift_x(int.from_bytes(e[:NBYTES], "big")) is None for _, e in invalid)

    print()
    print("/* Points for run_ec_pubkey_parse_test, as x and y.")
    print(" * Valid points:")
    for i, (label, _) in enumerate(valid):
        print(" *  %2d: %s" % (i, label))
    print(" * Points with a valid x only:")
    for i, (label, _) in enumerate(xvalid):
        print(" *  %2d: %s" % (i, label))
    print(" * Points with an invalid x:")
    for i, (label, _) in enumerate(invalid):
        print(" *  %2d: %s" % (i, label))
    print(" */")
    print("#define SECP256K1_TESTS_P521_PARSE_VALID " + " \\\n".join(byte_table([xy(pt) for _, pt in valid])))
    define("PARSE_XVALID", byte_table([e for _, e in xvalid]))
    define("PARSE_INVALID", byte_table([e for _, e in invalid]))
    define("G_UNCOMPRESSED", byte_array(uncompressed(G) + b"\x00"),
           "The generator, uncompressed and compressed, each followed by one byte that nothing may read.")
    define("G_COMPRESSED", byte_array(compressed(G) + b"\x00"))

    # Public key comparison and sorting.
    x1, x2 = sorted([rand_point()[0], rand_point()[0]])
    define("CMP_PK1", byte_array(b"\x02" + b66(x1)), "Two public keys with an even y, the first with the smaller x.")
    define("CMP_PK2", byte_array(b"\x02" + b66(x2)))
    # The first byte of an x is 0 or 1, so the keys differ in the second one.
    tops = [t for t in range(1, 256) if lift_x(t << (8 * NBYTES - 16))][:5]
    keys = [bytes([2, 0, t]) for t in tops[2:]] + [bytes([3, 0, t]) for t in tops[:2]]
    assert keys == sorted(keys)
    define("SORT_PKS", ["{ " + ", ".join("{ 0x%02x, 0x%02x, 0x%02x }" % tuple(k) for k in keys) + " }"],
           "Five public keys in sorted order. Their x is a zero byte and the given byte followed by zeros.")

    # ECDSA verification edge cases.
    pt = lift_x(N)
    define("ECDSA_R0_PUBKEY", byte_array(compressed(pt if pt else G)),
           "A public key with x = n, which is 0 mod n." if pt else
           "The generator. There is no point with x = n on this curve.")
    r = 2
    while lift_x(r) is None or lift_x(r + N) is None:
        r += 1
    assert r + N < P
    define("ECDSA_MSG0_R", ["%d" % r], "The smallest r > 1 for which r and r + n are both the x of a point, "
           "and public keys with these x. A signature (r, r) for message 0 has R = Q.")
    define("ECDSA_MSG0_PUBKEY", byte_array(compressed(lift_x(r))))
    define("ECDSA_MSG0_PUBKEY2", byte_array(compressed(lift_x(r + N))))
    # Verification also tries r + n as x of the point if r is below p - n. This r is the largest
    # below that bound for which r and r + n are both the x of a point.
    r = next(v for v in range(P - N - 1, 0, -1) if lift_x(v) and lift_x(v + N))
    assert P - N - r < 64
    rinv = pow(r, -1, N)
    define("ECDSA_MSG1_R", byte_array(b66(r)), "The largest r below p - n for which r and r + n are both the x of a point, "
           "and the keys (R - G)/r for these two points R. A signature (r, 1) for message 1 has G + r*Q = R.")
    define("ECDSA_MSG1_PUBKEY", byte_array(compressed(mul(rinv, add(lift_x(r), neg(G))))))
    define("ECDSA_MSG1_PUBKEY2", byte_array(compressed(mul(rinv, add(lift_x(r + N), neg(G))))))
    big_r = rand_point()
    r = big_r[0] % N
    define("ECDSA_MSGNEG1_R", byte_array(b66(r)), "r = x(R) for a random R, and the key (R + G)/r. "
           "A signature (r, 1) for message -1 has -G + r*Q = R.")
    define("ECDSA_MSGNEG1_PUBKEY", byte_array(compressed(mul(pow(r, -1, N), add(big_r, G)))))
    # x = 0 is the smallest x of a point, so r = p - n has (r + n) mod p = 0.
    r = P - N
    zero_pt = lift_x(0)
    assert 0 < r < N
    define("ECDSA_OVERFLOW_R", byte_array(b66(r)), "r = p - n, so that (r + n) mod p = 0, and the key R/r for the point R "
           "with x = 0. A signature (r, 1) for message 0 has that R, whose x is 0.")
    define("ECDSA_OVERFLOW_PUBKEY", byte_array(compressed(mul(pow(r, -1, N), zero_pt))))
    while True:
        k, d = rand_scalar(), rand_scalar()
        m = -MUL_G(k)[0] * d % N
        if m & 0xFF != 0xAA:
            break
    define("ECDSA_S0_NONCE", byte_array(b66(k)), "Nonces k and n - k, a key d and the message -x(k*G)*d, for which s is zero.")
    define("ECDSA_S0_NONCE2", byte_array(b66(N - k)))
    define("ECDSA_S0_KEY", byte_array(b66(d)))
    define("ECDSA_S0_MSG", byte_array(b66(m)))

    # ECDSA known answers. The first two are the signatures with SHA-512 of RFC 6979 A.2.7.
    cases = [(b66(RFC6979_KEY), b"\x00\x00" + hashlib.sha512(message).digest()) for message, _, _, _ in RFC6979_SIGS]
    cases += [(b66(rand_scalar()), b66(rng.bits(512))) for _ in range(2)]
    cases += [(b66(rand_scalar()), b66(rng.bits(8 * NBYTES))) for _ in range(2)]
    cases += [(b66(1), b66(rng.bits(512))), (b66(N - 1), b66(rng.bits(512))),
              (b66(rand_scalar()), b66(0)), (b66(rand_scalar()), b66(N)), (b66(rand_scalar()), b66(all_ones))]
    print()
    print("/* ECDSA signatures with the default nonce function, which is RFC 6979 with HMAC-SHA-512.")
    print(" * The first two are the signatures with SHA-512 of RFC 6979 A.2.7 for the messages")
    print(" * \"sample\" and \"test\", with the smaller of s and n - s. A message of the library")
    print(" * is the digest with two zero bytes in front. The last three messages are 0, n and")
    print(" * 2^528 - 1. */")
    print("static const struct {")
    print("    unsigned char seckey[66];")
    print("    unsigned char msg[66];")
    print("    unsigned char pubkey[133];")
    print("    unsigned char sig[132];")
    print("} secp256k1_tests_p521_ecdsa_kat[] = {")
    for seckey, msg in cases:
        pub = uncompressed(MUL_G(int.from_bytes(seckey, "big")))
        print("    {")
        for field in (seckey, msg, pub, ecdsa_sig_bytes(seckey, msg)):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")

    # ECDH known answers.
    print()
    print("/* ECDH with the default hash function, which is SHA-256 of the compressed point. */")
    print("static const struct {")
    print("    unsigned char seckey[66];")
    print("    unsigned char pubkey[133];")
    print("    unsigned char secret[32];")
    print("} secp256k1_tests_p521_ecdh_kat[] = {")
    for _ in range(4):
        d, pub = rand_scalar(), rand_point()
        print("    {")
        for field in (b66(d), uncompressed(pub), hashlib.sha256(compressed(mul(d, pub))).digest()):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")

    # Public key recovery edge cases.
    def pad(text):
        return (text + b"." * NBYTES)[:NBYTES]

    msg = pad(b"This is a very secret message...")
    m = int.from_bytes(msg, "big") % N
    counter = 0
    while True:
        k = int.from_bytes(pad(b"This is the nonce we will use %d..." % counter), "big") % N
        big_r = MUL_G(k)
        r, s = big_r[0] % N, m * pow(k, -1, N) % N
        recid = (big_r[1] & 1) ^ (s > N // 2)
        if recid == 0 and big_r[0] < N:
            break
        counter += 1
    define("RECOVERY_MSG", byte_array(msg), "A message and its signature with the nonce 'This is the nonce we will use "
           "%d...' and the invalid secret key 0. The recovery id of this signature is 0. Recovery gives the point at "
           "infinity for it and a valid key for the id 1." % counter)
    define("RECOVERY_SIG_KEY0", byte_array(b66(r) + b66(min(s, N - s))))
    r = 2
    while lift_x(r) is None or lift_x(r + N) is None:
        r += 1
    assert r < 128
    zeros = bytes(NBYTES - 1)
    define("RECOVERY_SIGB", byte_array(b66(r) + b66(r)),
           "The signature (%d, %d), which can be recovered with all 4 recovery ids, in compact form and in DER." % (r, r))
    define("RECOVERY_SIGB_DER", ["{0x30, 0x06, 0x02, 0x01, 0x%02x, 0x02, 0x01, 0x%02x}" % (r, r)])
    define("RECOVERY_SIGB_DER_ALT1", byte_array(bytes([0x30, NBYTES + 5, 0x02, NBYTES]) + zeros + bytes([r, 0x02, 0x01, r])),
           "The same signature with leading zeros, first in r and then in s, as integers of 66 and of 67 bytes.")
    define("RECOVERY_SIGB_DER_ALT2", byte_array(bytes([0x30, NBYTES + 5, 0x02, 0x01, r, 0x02, NBYTES]) + zeros + bytes([r])))
    define("RECOVERY_SIGB_DER_ALT3", byte_array(bytes([0x30, NBYTES + 6, 0x02, NBYTES + 1, 0]) + zeros + bytes([r, 0x02, 0x01, r])))
    define("RECOVERY_SIGB_DER_ALT4", byte_array(bytes([0x30, NBYTES + 6, 0x02, 0x01, r, 0x02, NBYTES + 1, 0]) + zeros + bytes([r])))
    # The highest byte of n + r is 1, so the integer needs no zero byte in front.
    define("RECOVERY_SIGB_DER_LONG", byte_array(bytes([0x30, NBYTES + 5, 0x02, NBYTES]) + b66(N + r) + bytes([0x02, 0x01, r])),
           "(n + %d, %d) in DER." % (r, r))
    assert lift_x(1) is not None
    define("RECOVERY_SIGC", byte_array(b66(1) + b66(1)), "The signature (1, 1). The curve has a point with x = 1.")

    # X-only public keys.
    define("XONLY_CMP_PK1", byte_array(b66(x1)), "The x coordinates of CMP_PK1 and CMP_PK2.")
    define("XONLY_CMP_PK2", byte_array(b66(x2)))

    # Schnorr signatures.
    def padded(data):
        return data + bytes(80 - len(data))

    msgs = [b66(rng.bits(528)), b66(rng.bits(528)), b"", b"\x11",
            rng.bits(136).to_bytes(17, "big"), rng.bits(640).to_bytes(80, "big"), bytes(NBYTES), b"\xff" * NBYTES]
    auxs = [None, b66(rng.bits(528)), None, b66(rng.bits(528)), bytes(NBYTES), b66(rng.bits(528)), b"\xff" * NBYTES, None]
    # Draw the random keys again until the signatures show all four combinations of the parities.
    parities = set()
    while len(parities) != 4:
        keys = [b66(rand_scalar()) for _ in msgs]
        keys[2], keys[3] = b66(1), b66(N - 1)
        valid = []
        parities = set()
        for seckey, msg, aux in zip(keys, msgs, auxs):
            sig, p_odd, r_odd = schnorr_sign(seckey, msg, aux)
            px = MUL_G(int.from_bytes(seckey, "big"))[0]
            assert schnorr_verify(px, msg, sig)
            parities.add((p_odd, r_odd))
            valid.append((seckey, b66(px), aux, msg, sig))
    print()
    print("/* Schnorr signatures for the scheme that src/modules/schnorrsig/main_p521_impl.h describes.")
    print(" * Without auxiliary randomness the signature is the one for 66 zero bytes. */")
    print("static const struct {")
    print("    unsigned char seckey[66];")
    print("    unsigned char pubkey[66];")
    print("    int has_aux;")
    print("    unsigned char aux[66];")
    print("    size_t msglen;")
    print("    unsigned char msg[80];")
    print("    unsigned char sig[132];")
    print("} secp256k1_tests_p521_schnorrsig_valid[] = {")
    for seckey, px, aux, msg, sig in valid:
        print("    {")
        for field in (seckey, px):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("        %d," % (aux is not None))
        print("        {\n" + "\n".join(byte_rows(aux or bytes(NBYTES), "            ")) + "\n        },")
        print("        %d," % len(msg))
        for field in (padded(msg), sig):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("    },")
    print("};")

    seckey, px, _, msg, sig = valid[0]
    d = int.from_bytes(seckey, "big")
    px_int = int.from_bytes(px, "big")
    if MUL_G(d)[1] & 1:
        d = N - d
    r, s = int.from_bytes(sig[:NBYTES], "big"), int.from_bytes(sig[NBYTES:], "big")
    e = schnorr_challenge(r, px_int, msg)
    k = (s - e * d) % N
    off_curve = rng.bits(520)
    while lift_x(off_curve) is not None:
        off_curve += 1
    other = rand_point()[0]
    invalid = [
        ("the nonce point has an odd y", msg, sig[:NBYTES] + b66((e * d - k) % N)),
        ("s is negated", msg, sig[:NBYTES] + b66(N - s)),
        ("the message differs in one bit", bytes([msg[0] ^ 1]) + msg[1:], sig),
        ("the message lacks its last byte", msg[:-1], sig),
        ("r is p", msg, b66(P) + sig[NBYTES:]),
        ("r is not the x of a point", msg, b66(off_curve) + sig[NBYTES:]),
        ("s is n", msg, sig[:NBYTES] + b66(N)),
        ("s*G - e*P is the point at infinity", msg, b66(other) + b66(schnorr_challenge(other, px_int, msg) * d % N)),
        # The nonce point is G, whose y is even.
        ("valid if r, which is p plus the x of G, is reduced modulo p", msg,
         b66(P + G[0]) + b66((1 + schnorr_challenge(P + G[0], px_int, msg) * d) % N)),
    ]
    assert not any(schnorr_verify(px_int, m, sg) for _, m, sg in invalid)
    print()
    print("/* Invalid Schnorr signatures for the first public key above:")
    for i, (label, _, _) in enumerate(invalid):
        print(" *  %d: %s" % (i, label))
    print(" */")
    print("static const struct {")
    print("    size_t msglen;")
    print("    unsigned char msg[80];")
    print("    unsigned char sig[132];")
    print("} secp256k1_tests_p521_schnorrsig_invalid[] = {")
    for _, m, sg in invalid:
        print("    {")
        print("        %d," % len(m))
        for field in (padded(m), sg):
            print("        {\n" + "\n".join(byte_rows(field, "            ")) + "\n        },")
        print("    },")
    print("};")
    assert G[1] % 2 == 0 and lift_x(0) is not None
    print()
    print("/* Byte strings that are not x-only public keys: an x that is not on the curve, p, and p plus the")
    print(" * x of G. The last two are the x of a point if they are reduced modulo p. */")
    print("static const unsigned char secp256k1_tests_p521_xonly_invalid[3][66] = " + "\n".join(byte_table([b66(off_curve), b66(P), b66(P + G[0])])) + ";")

    # MuSig2.
    print()
    print("/* MuSig2 sessions of two signers for the scheme that src/modules/musig/main_p521_impl.h")
    print(" * describes. The second session has the same key twice. */")
    print("static const struct {")
    print("    unsigned char seckey[2][66];")
    print("    unsigned char secrand[2][66];")
    print("    unsigned char msg[66];")
    print("    unsigned char agg_pk[66];")
    print("    unsigned char pubnonce[2][134];")
    print("    unsigned char aggnonce[134];")
    print("    unsigned char partial_sig[2][66];")
    print("    unsigned char sig[132];")
    print("} secp256k1_tests_p521_musig_kat[] = {")
    parities = set()
    sessions = 0
    while len(parities) < 4 or sessions < 4:
        seckeys = [b66(rand_scalar()), b66(rand_scalar())]
        if sessions == 1:
            seckeys[1] = seckeys[0]
        secrands = [b66(rng.bits(528)), b66(rng.bits(528))]
        msg = b66(rng.bits(528))
        agg_x, pubnonces, aggnonce, partials, sig, p_odd, r_odd = musig_sign(seckeys, secrands, msg)
        if sessions >= 4 and (p_odd, r_odd) in parities:
            continue
        parities.add((p_odd, r_odd))
        sessions += 1

        def rows(data):
            return "{\n" + "\n".join(byte_rows(data, "            ")) + "\n        }"

        print("    {")
        for group in (seckeys, secrands):
            print("        {" + ", ".join(rows(x) for x in group) + "},")
        print("        " + rows(msg) + ",")
        print("        " + rows(agg_x) + ",")
        print("        {" + ", ".join(rows(x) for x in pubnonces) + "},")
        print("        " + rows(aggnonce) + ",")
        print("        {" + ", ".join(rows(x) for x in partials) + "},")
        print("        " + rows(sig))
        print("    },")
    print("};")

    # Modular inversion.
    def divsteps(modulus, x):
        """The number of divsteps, starting with delta = 1/2, after which g is zero."""
        delta2, f, g, steps = 1, modulus, x, 0
        while g:
            if delta2 > 0 and g & 1:
                delta2, f, g = 2 - delta2, g, (g - f) >> 1
            else:
                delta2, g = 2 + delta2, (g + (g & 1) * f) >> 1
            steps += 1
        return steps

    # The inversion in constant time runs 21 rounds of 59 divsteps. These inputs come from a search
    # for many divsteps and are not done after 19 rounds. Random inputs need about 1050. The search
    # found no input that needs the last round.
    hard_fe = int("00b31440ccaa933309caf6a9cd616ef6a2c398a83b8794dc10f5d0f00e222eee"
                  "2c799aadc9141cb4b9b800ea5478758986c2aeaa4ba4d6fa1076be64df12cee9"
                  "073c", 16)
    hard_scalar = int("01529a1eef8ec13de171f56562fd61d62eae33d44ff21e84198a02c3055a8d37"
                      "c62204ab3d1861713f9d1376ef150554bac850bf99e62cc6728c496837cc9964"
                      "f84c", 16)
    assert divsteps(P, hard_fe) == 1126 and divsteps(N, hard_scalar) == 1133
    assert 19 * 59 < min(1126, 1133) and max(1126, 1133) <= 20 * 59

    def pair(first, second):
        return ["{"] + first[:-1] + [first[-1] + ","] + second + ["}"]

    define("INVERSE_FE_CASE", pair(fe(hard_fe), fe(pow(hard_fe, -1, P))),
           "A field element whose inversion needs 1126 divsteps, and its inverse.")
    define("INVERSE_SCALAR_CASE", pair(scalar(hard_scalar), scalar(pow(hard_scalar, -1, N))),
           "A scalar whose inversion needs 1133 divsteps, and its inverse.")

    print()
    print("/* Modular inversion: a number, an odd modulus of up to 521 bits and the inverse. The sizes of")
    print(" * the moduli lie around the limbs of 62 bits. */")
    print("static const struct {")
    print("    unsigned char x[66];")
    print("    unsigned char modulus[66];")
    print("    unsigned char inverse[66];")
    print("} secp256k1_tests_p521_modinv[] = {")
    # A stream of its own keeps these vectors independent of the sections above.
    modinv_rng = Rng("secp256k1/tests/521/modinv")
    for i in range(16):
        bits = (521, 520, 497, 496, 435, 373, 311, 257)[i % 8]
        while True:
            modulus = (1 << (bits - 1)) | modinv_rng.below(1 << (bits - 1)) | 1
            x = modinv_rng.below(modulus)
            try:
                inverse = pow(x, -1, modulus)
            except ValueError:
                continue
            break
        print("    {")
        for field in (b66(x), b66(modulus), b66(inverse)):
            print("        {")
            print("\n".join(byte_rows(field, "            ")))
            print("        },")
        print("    },")
    print("};")
    print()
    print("#endif /* SECP256K1_TESTS_VECTORS_P521_H */")


if __name__ == "__main__":
    main()
