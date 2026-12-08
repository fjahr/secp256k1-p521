""" Prints the constants that the C code uses for secp521r1.

Compare the output with the values in the source files that are named in it.
"""

load("secp521r1_params.sage")

def words(v, n=17, per_line=4, indent="    "):
    """v as n 32-bit words in C syntax, most significant word first. The top word is on its own line."""
    w = ["0x%08xul" % ((int(v) >> (32 * i)) & 0xffffffff) for i in reversed(range(n))]
    lines = [w[:n % per_line]] if n % per_line else []
    lines += [w[i:i + per_line] for i in range(n % per_line, n, per_line)]
    return ",\n".join(indent + ", ".join(l) for l in lines)

E = (P + 1) // 4
assert E == 2^519

print("Field prime, used in src/field_10x53_impl.h and src/field_10x53_int128_impl.h:")
print("  2^521 mod p              = %d" % (2^521 % P))
print("  2^(10*53) mod p          = %d" % (2^530 % P))
print("  lowest 53 bits of p      = 0x%X" % (P % 2^53))
print("  top 44 bits of p         = 0x%X" % (P >> (9 * 53)))
print("  p^-1 mod 2^62            = 0x%X" % inverse_mod(P, 2^62))
print("  2^521 / 2^(8*62)         = %d" % (2^521 // 2^496))
print()
print("Square root exponent, used in src/field_p521_impl.h:")
print("  (p+1)/4                  = 2^%d" % E.valuation(2))
print()

def limbs64(v, n):
    """v as n 64-bit limbs in C syntax, least significant limb first."""
    return ["0x%016XULL" % ((int(v) >> (64 * i)) & (2^64 - 1)) for i in range(n)]

def limbs62(v):
    """v as nine limbs of 62 bits in C syntax, least significant limb first."""
    return ["0x%XLL" % ((int(v) >> (62 * i)) & (2^62 - 1)) for i in range(9)]

assert 2^520 < N < 2^521
print("Group order, used in src/scalar_9x64_impl.h:")
print("  n in 64-bit limbs, SECP256K1_N_0 to SECP256K1_N_8:")
for limb in limbs64(N, 9):
    print("    " + limb)
print("  2^521 - n has %d bits. In 64-bit limbs, the values of SECP256K1_N_C_0 to SECP256K1_N_C_4:" % (2^521 - N).nbits())
for limb in limbs64(2^521 - N, 5):
    print("    " + limb)
print("  n/2 rounded down in 64-bit limbs, SECP256K1_N_H_0 to SECP256K1_N_H_8:")
for limb in limbs64(N // 2, 9):
    print("    " + limb)
print("  n in limbs of 62 bits:")
print("    " + ", ".join(limbs62(N)))
print("  n^-1 mod 2^62            = 0x%X" % inverse_mod(N, 2^62))
print()
print("Curve constants, used in src/group_p521_impl.h:")
print("  b =")
print(words(B))
print("  -3 =")
print(words(F(-3)))
print("  G.x =")
print(words(G[0]))
print("  G.y =")
print(words(G[1]))
print()
print("Offset of the signed digits in the multiplication in constant time, used in src/ecmult_const_impl.h:")
print("  2^525 - 1 mod n =")
print(words((2^525 - 1) % N))
print()
print("Constants of the ECDSA verification, used in src/ecdsa_impl.h:")
assert 2*N > P
print("  n =")
print(words(N))
print("  p - n =")
print(words(P - N))
