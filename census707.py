#!/usr/bin/env python3
"""Erdos #707 census: 4-element Sidon sets of diameter <= 50 embedding in a
perfect difference set (PDS) of prime-power order q <= 37.

For each prime power q in [3, 37] a Singer PDS D in Z_v, v = q^2+q+1, is
constructed from GF(q^3) (trace-zero exponents of a primitive element) and
checked directly to be a perfect difference set.  By the Huang-Schmidt
uniqueness theorem for cyclic projective planes of order < 41, every PDS
of these orders is equivalent to D under a unit multiplier and a
translation, so testing A against all u*D + t (u a unit mod v) tests A
against every PDS of order q.

A = {0,a,b,d} embeds at order q iff its residues mod v are distinct and
some translate of A lies in some u*D, equivalently iff A is affine
equivalent (x -> s*x + t, s a unit mod v) to a 4-subset of D.  The test
below enumerates the 4-subsets of D, reduces each to a canonical form
(minimum sorted normalisation sending an ordered pair with unit
difference to (0,1)), and looks up the canonical form of A.  The rare A
all of whose pair differences share a factor with v is tested directly
by solving for the unit scale from the images of 0 and a.  verify707.py redoes the census by a different
parametrisation (images of 0 and of a pivot element).

Output: per-order counts (diameter <= 50 and the diameter <= 20 subcensus),
cumulative embedded count, and the list of sets embedding at no q <= 37.
Standard library only; deterministic seeds.
"""
import hashlib
import itertools
import math
import random
import time

# ---------- polynomials over F_p (tuples of coefficients, low to high) ----------
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)

def padd(a, b, p, sgn=1):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0)
                  + sgn * (b[i] if i < len(b) else 0)) % p for i in range(n)])

def pmul(a, b, mod, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    dm = len(mod) - 1
    inv_lead = pow(mod[-1], -1, p)
    r = list(trim(r))
    while len(r) - 1 >= dm and any(r):
        deg = len(r) - 1
        c = r[deg] * inv_lead % p
        if c:
            for i in range(dm + 1):
                r[deg - dm + i] = (r[deg - dm + i] - c * mod[i]) % p
        r = list(trim(r))
    return trim(r)

def ppow(a, e, mod, p):
    r = (1,)
    while e:
        if e & 1:
            r = pmul(r, a, mod, p)
        a = pmul(a, a, mod, p)
        e >>= 1
    return r

def pgcd(a, b, p):
    while b != (0,):
        r = list(a)
        db = len(b) - 1
        inv = pow(b[-1], -1, p)
        while len(r) - 1 >= db and any(r):
            deg = len(r) - 1
            c = r[deg] * inv % p
            if c:
                for i in range(db + 1):
                    r[deg - db + i] = (r[deg - db + i] - c * b[i]) % p
            r = list(trim(r))
        a, b = b, trim(r)
    return a

def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def find_irreducible(p, f):
    """Rabin test, deterministic seed."""
    rng = random.Random(12345 + p * 100 + f)
    x = (0, 1)
    while True:
        coeffs = [rng.randrange(p) for _ in range(f)] + [1]
        if coeffs[0] == 0:
            continue
        mod = tuple(coeffs)
        if ppow(x, p ** f, mod, p) != x:
            continue
        if all(len(pgcd(mod, padd(ppow(x, p ** (f // r), mod, p), x, p, -1), p)) == 1
               for r in factorize(f)):
            return mod

def singer(p, e):
    """Singer PDS of order q = p^e in Z_{q^2+q+1} via GF(p^{3e})."""
    q = p ** e
    f = 3 * e
    mod = find_irreducible(p, f)
    n = p ** f - 1
    fac = factorize(n)
    rng = random.Random(999 + q)
    while True:
        g = trim([rng.randrange(p) for _ in range(f)])
        if g != (0,) and all(ppow(g, n // r, mod, p) != (1,) for r in fac):
            break
    v = q * q + q + 1
    D, cur = [], (1,)
    for i in range(v):
        tr = padd(padd(cur, ppow(cur, q, mod, p), p),
                  ppow(cur, q * q, mod, p), p)
        if tr == (0,):
            D.append(i)
        cur = pmul(cur, g, mod, p)
    assert len(D) == q + 1, (q, len(D))
    assert len({(x - y) % v for x in D for y in D if x != y}) == v - 1
    return D

# ---------- census ----------
def sidon_sets(dmax):
    out = []
    for d in range(3, dmax + 1):
        for a in range(1, d):
            for b in range(a + 1, d):
                s = (0, a, b, d)
                if len({s[j] - s[i] for i in range(4)
                        for j in range(i + 1, 4)}) < 6:
                    continue
                if s <= (0, d - b, d - a, d):  # one per reflection pair
                    out.append(s)
    return out

def canonical(vals, v, inv):
    best = None
    for i in range(4):
        vi = vals[i]
        for j in range(4):
            if i == j:
                continue
            diff = (vals[j] - vi) % v
            w = inv.get(diff)
            if w is None:
                continue
            norm = tuple(sorted((x - vi) * w % v for x in vals))
            if best is None or norm < best:
                best = norm
    return best

def embeds_general(A, D, v):
    """Direct test x + s*A subset of D, s a unit: parametrise by the
    images x of 0 and y of A[1], solving s*A[1] = y - x (mod v)."""
    ind = [False] * v
    for x in D:
        ind[x] = True
    a, b, d = A[1], A[2], A[3]
    g = math.gcd(a, v)
    vp = v // g
    inv_ap = pow(a // g, -1, vp) if vp > 1 else 0
    for x in D:
        for y in D:
            diff = (y - x) % v
            if diff % g:
                continue
            s0 = (diff // g) * inv_ap % vp if vp > 1 else 0
            for k in range(g):
                s = s0 + k * vp
                if math.gcd(s, v) > 1:
                    continue
                if ind[(x + s * b) % v] and ind[(x + s * d) % v]:
                    return True
    return False

def census_order(sets, D, v):
    inv = {u: pow(u, -1, v) for u in range(1, v) if math.gcd(u, v) == 1}
    forms = set()
    for S in itertools.combinations(D, 4):
        c = canonical(S, v, inv)
        if c is not None:  # subsets with no unit pair difference can only
            forms.add(c)   # match A with none, handled by brute force
    out = []
    for A in sets:
        if len({a % v for a in A}) < 4:
            out.append(False)
            continue
        c = canonical([a % v for a in A], v, inv)
        out.append(c in forms if c is not None
                   else embeds_general(A, D, v))
    return out

PRIME_POWERS = [(3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (11, 1),
                (13, 1), (2, 4), (17, 1), (19, 1), (23, 1), (5, 2), (3, 3),
                (29, 1), (31, 1), (2, 5), (37, 1)]

def main():
    t0 = time.time()
    sets = sidon_sets(50)
    sets20 = [s for s in sets if s[3] <= 20]
    print(f"sets diameter<=50: {len(sets)}   diameter<=20: {len(sets20)}")
    remaining = set(range(len(sets)))
    lines = []
    for p, e in PRIME_POWERS:
        q = p ** e
        v = q * q + q + 1
        D = singer(p, e)
        emb = census_order(sets, D, v)
        newly = sum(1 for i in remaining if emb[i])
        remaining = {i for i in remaining if not emb[i]}
        cum = len(sets) - len(remaining)
        emb20 = sum(1 for s, f in zip(sets, emb) if f and s[3] <= 20)
        print(f"q={q:2d} v={v:4d} embedded_d50={sum(emb):4d} newly={newly:4d} "
              f"cumulative={cum:4d} remaining={len(remaining):4d} "
              f"embedded_d20={emb20:3d}")
        lines.append(f"q={q} v={v} D={D}")
    rem = [sets[i] for i in sorted(remaining)]
    rem20 = [s for s in rem if s[3] <= 20]
    print(f"embedded at some q<=37: {len(sets) - len(rem)} of {len(sets)}; "
          f"remaining {len(rem)} (diameter<=20: {len(rem20)} of {len(sets20)})")
    print("remaining diameter<=20:", rem20)
    blob = "\n".join(f"{a} {b} {c} {d}" for a, b, c, d in rem) + "\n"
    print("remaining sha256:", hashlib.sha256(blob.encode()).hexdigest())
    with open("remaining.txt", "w") as fh:
        fh.write(blob)
    with open("singer_sets.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"elapsed {time.time() - t0:.1f}s")

if __name__ == "__main__":
    main()
