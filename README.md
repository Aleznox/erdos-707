# Erdős #707 — size-4 Sidon census to diameter 50, PDS orders q ≤ 37

Erdős problem #707 ($1000 prize) asked whether every finite Sidon set
embeds in a perfect difference set (PDS). It is already answered in the
negative in general: Hall (1947) and Alexeev–Mixon (arXiv:2510.19804)
gave size-5 counterexamples. The size-4 case is the open piece, with
{0,1,3,11} and {0,1,4,11} as candidate counterexamples (Mueller).
This package is a finite census bearing on the size-4 case; it does not
decide whether any size-4 set fails to embed at every order.

## Claim (verified computationally)

Let A = {0,a,b,d} range over the 8,628 four-element Sidon sets of
diameter d ≤ 50, one per reflection pair. Say A embeds at order q if its
residues mod v = q²+q+1 are distinct and some translate of A lies in a
perfect difference set in Z_v. For every prime power 3 ≤ q ≤ 37 the
number of these sets embedding at order q, the number embedding there
for the first time as q increases, and the cumulative count are:

| q | v | embed at q | newly | cumulative | of diameter ≤ 20 |
|---:|---:|---:|---:|---:|---:|
| 3 | 13 | 480 | 480 | 480 | 32 |
| 4 | 21 | 277 | 260 | 740 | 20 |
| 5 | 31 | 1299 | 1185 | 1925 | 84 |
| 7 | 57 | 1119 | 853 | 2778 | 68 |
| 8 | 73 | 666 | 472 | 3250 | 34 |
| 9 | 91 | 822 | 523 | 3773 | 44 |
| 11 | 133 | 1682 | 971 | 4744 | 100 |
| 13 | 183 | 1466 | 715 | 5459 | 64 |
| 16 | 273 | 300 | 92 | 5551 | 17 |
| 17 | 307 | 2148 | 772 | 6323 | 109 |
| 19 | 381 | 1410 | 338 | 6661 | 71 |
| 23 | 553 | 1952 | 464 | 7125 | 100 |
| 25 | 651 | 654 | 113 | 7238 | 29 |
| 27 | 757 | 788 | 125 | 7363 | 43 |
| 29 | 871 | 2060 | 321 | 7684 | 90 |
| 31 | 993 | 1605 | 182 | 7866 | 72 |
| 32 | 1057 | 395 | 23 | 7889 | 20 |
| 37 | 1407 | 1365 | 108 | 7997 | 67 |

In particular **7,997 of the 8,628 sets embed at some prime-power order
q ≤ 37, and 631 embed at none of them** (listed in `remaining.txt`,
sha256 `5d090e9539edbb61441c20ec72a6ca3f4ca7cd6d82d5f99a7d4865621e28ac97`).
In the diameter ≤ 20 subcensus, 381 of 401 embed at some q ≤ 37; the 20
that do not are {0,1,3,11}, {0,1,4,11}, {0,1,7,12}, {0,1,9,13},
{0,2,7,13}, {0,4,7,13}, {0,4,5,14}, {0,1,5,16}, {0,3,10,16},
{0,3,12,16}, {0,4,7,16}, {0,6,7,16}, {0,1,14,17}, {0,1,14,18},
{0,5,7,18}, {0,1,13,19}, {0,3,13,19}, {0,1,7,20}, {0,3,4,20} and
{0,7,11,20}. No claim is made about orders q > 37: a set listed as
remaining may well embed at a larger order.

By Huang–Schmidt (Des. Codes Cryptogr. 50 (2009), 253–266), every
cyclic projective plane of order n < 41 is Desarguesian, so for q ≤ 37
every PDS is equivalent under a unit multiplier and a translation to the
Singer set used here, and no PDS of non-prime-power order ≤ 37 exists.
(Order 2 is impossible by size: a PDS there has 3 elements.) The census
therefore covers **all** perfect difference sets of order ≤ 37, not only
Singer sets.

## Prior work and credit

- David Balsa, submission 6iqfuf on erdosproblemaday.com (VERIFIED,
  reviewed 2026-12-27), computed this census for diameter ≤ 20 and
  prime-power orders m ≤ 11: counts 32/20/84/68/34/44/100, cumulative
  264 of 401. Our diameter ≤ 20, q ≤ 11 control reproduces those counts
  exactly. Balsa then extended it in public repositories:
  davidbp87-droid/erdos-707-sidon-pds-q37 (2026-12-27) gives diameter
  ≤ 20 at all prime-power orders q ≤ 37 exactly, with the same 20
  remaining sets (381 of 401) found here, and
  davidbp87-droid/erdos-707-sidon-pds-d40-q127 (2026-12-28) gives
  diameter ≤ 40 at q ≤ 37 exactly and Singer orders q ≤ 127. Credit to
  Balsa for those ranges; they are not claimed as new here. New here:
  diameters 41–50 at prime-power orders q ≤ 37 (the full diameter ≤ 50
  table above, whose diameter ≤ 40 part confirms Balsa's).
- Iban Ameztoy, submission r4lnh3 (VERIFIED, 2026-12-28), proved
  structural restrictions on the two candidate patterns {0,1,3,11} and
  {0,1,4,11} in cyclic planes, crediting Balsa's census and Tong Niu's
  finite search.
- Tong Niu (arXiv:2604.25214, withdrawn) checked dilations of the two
  candidate patterns against Singer sets for prime powers q ≤ 317 and
  reported a density formula for non-extending size-4 sets in [0,N],
  N ≤ 50. No per-order census table for diameters 41–50 at orders q ≤ 37 was
  located in searches on 2026-12-29
  (erdosproblemaday.com submissions for #707, web and GitHub).
- Singer (1938) for the construction; Hall (1947) and Alexeev–Mixon
  (arXiv:2510.19804) for the negative answer in general; Mueller for the
  size-4 candidate patterns.

## Method

`census707.py` constructs a Singer set D for each prime power q ≤ 37
from GF(q³) (trace-zero exponents of a primitive element; the sets are
written to `singer_sets.txt`) and checks D is a PDS directly. A embeds
at order q iff A is affine equivalent (x ↦ sx+t, s a unit mod v) to a
4-subset of D; the census enumerates the 4-subsets of D, reduces each to
a canonical form under affine maps, and looks up A's canonical form,
with a direct scale-solving test for the sets all of whose pair
differences share a factor with v.

`verify707.py` is independent: no finite fields, no canonical forms. It
re-checks each D from the PDS definition and redoes the whole census by
parametrising embeddings x+sA ⊆ D through the images of 0 and a pivot
element, solving s·pivot = y−x (mod v) with all lifts. It asserts the
full table above, the Balsa control counts, the 631 remaining sets and
their sha256, and controls ({0,1,3,11}, {0,1,4,11} embed nowhere
q ≤ 37; {0,1,3,7} does embed).

## Reproduce

```
python3 census707.py    # ~7 s, stdlib only; rewrites results data files
python3 verify707.py    # ~6 s, stdlib only; prints PASS
```

## AI disclosure

Code and text were written by Muse (Anthropic), directed by Aleznox.
No human mathematician has reviewed this. MIT license.
