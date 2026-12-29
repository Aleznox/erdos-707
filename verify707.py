#!/usr/bin/env python3
"""Independent verifier for the Erdos #707 census in this package.

Different method from census707.py: no finite fields and no canonical
forms.  It takes the Singer sets D listed in singer_sets.txt, checks each
one directly from the definition of a perfect difference set, and tests
every Sidon set A = {0,a,b,d} (diameter <= 50, up to reflection) by
parametrising embeddings x + s*A subset of D (s a unit mod v) through the
images x of 0 and y of a pivot element, solving s*pivot = y - x (mod v)
including all lifts when gcd(pivot, v) > 1.

Checks: the Balsa frontier control (diameter <= 20, q <= 11 counts
32/20/84/68/34/44/100), the full per-order table, the cumulative
7997 of 8628 embedded at some prime-power order q <= 37, the 631
remaining sets (sha256, file contents, diameter <= 20 list), and
controls ({0,1,3,11} and {0,1,4,11} embed at no q <= 37;
{0,1,3,7} does embed).  Standard library only.
"""
import hashlib
import math
import time

EXPECTED = {  # q: (embedded diameter<=50, newly, cumulative, embedded d<=20)
    3: (480, 480, 480, 32), 4: (277, 260, 740, 20),
    5: (1299, 1185, 1925, 84), 7: (1119, 853, 2778, 68),
    8: (666, 472, 3250, 34), 9: (822, 523, 3773, 44),
    11: (1682, 971, 4744, 100), 13: (1466, 715, 5459, 64),
    16: (300, 92, 5551, 17), 17: (2148, 772, 6323, 109),
    19: (1410, 338, 6661, 71), 23: (1952, 464, 7125, 100),
    25: (654, 113, 7238, 29), 27: (788, 125, 7363, 43),
    29: (2060, 321, 7684, 90), 31: (1605, 182, 7866, 72),
    32: (395, 23, 7889, 20), 37: (1365, 108, 7997, 67),
}
REMAINING_SHA256 = \
    "5d090e9539edbb61441c20ec72a6ca3f4ca7cd6d82d5f99a7d4865621e28ac97"
REMAINING_D20 = [(0, 1, 3, 11), (0, 1, 4, 11), (0, 1, 7, 12), (0, 1, 9, 13),
                 (0, 2, 7, 13), (0, 4, 7, 13), (0, 4, 5, 14), (0, 1, 5, 16),
                 (0, 3, 10, 16), (0, 3, 12, 16), (0, 4, 7, 16), (0, 6, 7, 16),
                 (0, 1, 14, 17), (0, 1, 14, 18), (0, 5, 7, 18), (0, 1, 13, 19),
                 (0, 3, 13, 19), (0, 1, 7, 20), (0, 3, 4, 20), (0, 7, 11, 20)]

def sidon_sets(dmax):
    out = []
    for d in range(3, dmax + 1):
        for a in range(1, d):
            for b in range(a + 1, d):
                s = (0, a, b, d)
                if len({s[j] - s[i] for i in range(4)
                        for j in range(i + 1, 4)}) < 6:
                    continue
                if s <= (0, d - b, d - a, d):
                    out.append(s)
    return out

def scale_table(pivot, D, v):
    """All (x, s) with x in D, s a unit, x + s*pivot in D."""
    g = math.gcd(pivot, v)
    vp = v // g
    inv_ap = pow(pivot // g, -1, vp) if vp > 1 else 0
    out = []
    for x in D:
        for y in D:
            diff = (y - x) % v
            if diff % g:
                continue
            s0 = (diff // g) * inv_ap % vp if vp > 1 else 0
            for k in range(g):
                s = s0 + k * vp
                if math.gcd(s, v) == 1:
                    out.append((x, s))
    return out

def census_order(sets, D, v):
    ind = [False] * v
    for x in D:
        ind[x] = True
    tables = {}
    out = []
    for A in sets:
        if len({a % v for a in A}) < 4:
            out.append(False)
            continue
        piv = min((1, 2, 3), key=lambda i: math.gcd(A[i], v))
        if A[piv] not in tables:
            tables[A[piv]] = scale_table(A[piv], D, v)
        o1, o2 = (A[i] for i in range(4) if i not in (0, piv))
        out.append(any(ind[(x + s * o1) % v] and ind[(x + s * o2) % v]
                       for x, s in tables[A[piv]]))
    return out

def main():
    t0 = time.time()
    singer = {}
    with open("singer_sets.txt") as fh:
        for line in fh:
            head, _, tail = line.partition("D=")
            q = int(head.split()[0].split("=")[1])
            singer[q] = eval(tail.strip())  # list of ints from our own file
    assert sorted(singer) == sorted(EXPECTED), sorted(singer)

    sets = sidon_sets(50)
    assert len(sets) == 8628 and sum(1 for s in sets if s[3] <= 20) == 401
    remaining = set(range(len(sets)))
    embedded_any = {}
    for q in sorted(singer):
        v = q * q + q + 1
        D = singer[q]
        assert len(D) == q + 1 and len(set(D)) == q + 1
        assert all(0 <= x < v for x in D)
        diffs = [(x - y) % v for x in D for y in D if x != y]
        assert sorted(diffs) == list(range(1, v)), q  # PDS by definition
        emb = census_order(sets, D, v)
        newly = sum(1 for i in remaining if emb[i])
        remaining = {i for i in remaining if not emb[i]}
        cum = len(sets) - len(remaining)
        emb20 = sum(1 for s, f in zip(sets, emb) if f and s[3] <= 20)
        got = (sum(emb), newly, cum, emb20)
        assert got == EXPECTED[q], (q, got, EXPECTED[q])
        for s, f in zip(sets, emb):
            embedded_any[s] = embedded_any.get(s, False) or f
        print(f"q={q:2d} OK embedded={got[0]} newly={newly} "
              f"cumulative={cum} embedded_d20={emb20}")
    assert [EXPECTED[q][3] for q in (3, 4, 5, 7, 8, 9, 11)] == \
        [32, 20, 84, 68, 34, 44, 100]  # Balsa frontier control
    rem = [sets[i] for i in sorted(remaining)]
    assert len(rem) == 631
    assert [s for s in rem if s[3] <= 20] == REMAINING_D20
    blob = "\n".join(f"{a} {b} {c} {d}" for a, b, c, d in rem) + "\n"
    assert hashlib.sha256(blob.encode()).hexdigest() == REMAINING_SHA256
    with open("remaining.txt") as fh:
        assert fh.read() == blob
    assert not embedded_any[(0, 1, 3, 11)]
    assert not embedded_any[(0, 1, 4, 11)]
    assert embedded_any[(0, 1, 3, 7)]
    print(f"PASS: 7997 of 8628 embed at some q<=37; 631 remain "
          f"(20 of diameter<=20); elapsed {time.time() - t0:.1f}s")

if __name__ == "__main__":
    main()
