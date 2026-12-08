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
