# Erdős #389 — computation and theory

Problem: for every n≥1, does there exist k≥1 with
n(n+1)…(n+k−1) ∣ (n+k)…(n+2k−1)? (Erdős–Straus; erdosproblems.com/389)
Status checked 2026-12-20: open, no proof/disproof. The minimal-k
values are OEIS A375071, which already reaches n=29
(a(28)=18,253,129,921,815); erdosproblems.com records Mehta's values
for n≤18. So the table below is an independent recomputation with
verifiable minimality certificates for n≤21 — the values themselves
are not new, and no extension of the known range is claimed.

This is a modest partial note: a self-contained formulation of the
witness criterion (THEORY.md; the candidate-prime reduction was
already observed in the erdosproblemaday write-up for #389 and is
implicit in Ulas, Int. J. Number Theory 9 (2013), 583–599) plus the
recomputation. General existence remains open.

## Files
- `search.c` — incremental D_p search (segmented-sieve factorisation,
  D_p in int8; optional binary witness certificate).
  Build: `gcc -O3 -march=native -o search search.c -lm`
  Run: `./search N KMAX [certfile]`
- `verify.c` — independent verifier (Legendre only, no shared code).
  `./verify N KMIN certfile` | `./verify --lower N KMAX certfile` |
  `./verify --check N K`
- `verify.py` — same verifier in Python (slow; cross-check for small n).
- `THEORY.md` — lemmas: epsilon decomposition, candidate-prime
  reduction, necessary condition, compensation, small-prime congruence,
  sufficient criterion; obstruction for general a.
- `cert12.bin`, `cert19.bin`, `cert20.bin`, `cert21.bin` —
  failure-witness certificates (uint32 w_k, prime, with D_{w_k}(k)<0
  for each k<k_min). These are large (up to 3.8 GB) and are not
  distributed with this note; sha256 hashes below, regenerable with
  `search.c`.

## Minimal k recomputed here (search.c, witness side checked by verify.c)
| n | k_min | x=n+k−1 |
|---|-------|---------|
| 1 | 1 | 1 |
| 2 | 5 | 6 |
| 3 | 4 | 6 |
| 4 | 207 | 210 |
| 5 | 206 | 210 |
| 6 | 2475 | 2480 |
| 7 | 984 | 990 |
| 8 | 8171 | 8178 |
| 9 | 8170 | 8178 |
| 10 | 45144 | 45153 |
| 11 | 45143 | 45153 |
| 12 | 3648830 | 3648841 |
| 13 | 3648829 | 3648841 |
| 14 | 7979077 | 7979090 |
| 15 | 7979076 | 7979090 |
| 16 | 58068862 | 58068877 |
| 17 | 58068861 | 58068877 |
| 18 | 255278295 | 255278312 |
| 19 | 255278294 | 255278312 |
| 20 | 1019547825 | 1019547844 |
| 21 | 1019547824 | 1019547844 |

Certificates (all re-verified end-to-end with the current verify.c on
2026-12-20; an earlier version of verify.c had an inverted sieve in
its primality test and could accept composite witnesses — the
certificates themselves are genuine, with all witnesses prime, but
only the re-verification counts):
- cert12.bin: 3,648,829 witnesses,
  sha256 71d1a54414b75a01724322298183abd04745263972157ae83b8825c905606908.
- cert19.bin: 255,278,293 witnesses, 974 MB, verified in 6.3 s,
  sha256 49700893836626cba7b6637f1647738f59c35fac21404968d74693109a834874.
- cert20.bin: 1,019,547,824 witnesses, 3.8 GB, verified in 49 s,
  sha256 34da93c420b125a8653637190e022af3573bdc69ec0a16f5b757c082fc3f43e3.
- cert21.bin: 1,019,547,823 witnesses, 3.8 GB, verified in 56 s,
  sha256 1c27a19b668ac6e4ba3354688e932e272c24b28e69933fc145b37ec169c1a603.

n≤11 agrees with the Lean-certified table; the full table n≤21 agrees
exactly with OEIS A375071. Growth: k roughly multiplies by ~4–9 per
+2 in n, so naive incremental search reaches n≈21 in
minutes–tens of minutes; n=22+ (k≳10¹⁰) is out of reach of this
method. (As a method exercise only, searches for n=22..25 found no
witness with k≤300,000,000; those bounds are far below the known
minima and are not claimed as results. The certificates were deleted;
hashes are in lower22_25.log and they are regenerable with search.c.)
