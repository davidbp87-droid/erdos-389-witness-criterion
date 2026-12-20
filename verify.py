#!/usr/bin/env python3
"""Independent verifier for Erdős #389 minimal-k certificates.

Usage:
  verify.py N KMIN CERTFILE   -- check witness certificate + D_p(KMIN)>=0
  verify.py --check N K       -- check single pair (n,k) via Legendre
  verify.py --lower N KMAX CERTFILE -- check no witness k<=KMAX

D_p(k) = v_p( prod_{i<k}(n+k+i) / prod_{i<k}(n+i) )
       = sum_{e>=1} [ floor((n+2k-1)/p^e) + floor((n-1)/p^e)
                      - 2*floor((n+k-1)/p^e) ]      (Legendre)
Certificate: binary little-endian uint32 w_k for k=1,2,... with D_{w_k}(k)<0.
This verifier shares no code with search.c: it recomputes every D from
Legendre's formula and checks primality of each witness by deterministic
Miller-Rabin (bases valid for < 3.3e24, far beyond our range).
"""
import struct
import sys


def D(n, k, p):
    a = n - 1
    x = n + k - 1
    total = 0
    q = p
    while q <= 2 * x - a:
        total += (2 * x - a) // q + a // q - 2 * (x // q)
        if q > (2 * x - a) // p:
            break
        q *= p
    return total


def is_prime(m):
    if m < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if m % p == 0:
            return m == p
    d, r = m - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13):
        x = pow(a, d, m)
        if x in (1, m - 1):
            continue
        for _ in range(r - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def primes_upto(N):
    sieve = bytearray(b"\x01") * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(N + 1) if sieve[i]]


def check_pair(n, k):
    """Return (True, min D) if (n,k) is a witness, else (False, witness p)."""
    worst = None
    for p in primes_upto(n + k - 1):  # p > n+k-1 => D_p >= 0 automatically
        d = D(n, k, p)
        if d < 0:
            return False, p
        worst = d if worst is None else min(worst, d)
    return True, worst


def check_cert(n, kmax, path):
    """Verify w_k prime and D_{w_k}(k)<0 for k=1..kmax."""
    with open(path, "rb") as fh:
        data = fh.read()
    if len(data) != 4 * kmax:
        return False, f"cert length {len(data)} != 4*{kmax}"
    witnesses = struct.unpack(f"<{kmax}I", data)
    for k, w in enumerate(witnesses, start=1):
        if not is_prime(w):
            return False, f"k={k}: witness {w} not prime"
        if D(n, k, w) >= 0:
            return False, f"k={k}: D_{w} >= 0, not a failure witness"
    return True, f"all {kmax} failure witnesses valid"


def main(argv):
    if argv[1] == "--check":
        n, k = int(argv[2]), int(argv[3])
        ok, info = check_pair(n, k)
        print(f"n={n} k={k} witness={ok} info={info}")
        return 0 if ok else 1
    if argv[1] == "--lower":
        n, kmax, path = int(argv[2]), int(argv[3]), argv[4]
        ok, info = check_cert(n, kmax, path)
        print(f"n={n} no witness k<={kmax}: {ok} ({info})")
        return 0 if ok else 1
    n, kmin, path = int(argv[1]), int(argv[2]), argv[3]
    ok, info = check_cert(n, kmin - 1, path)
    print(f"minimality cert: {ok} ({info})")
    if not ok:
        return 1
    ok, info = check_pair(n, kmin)
    print(f"n={n} k={kmin} witness={ok} min_D={info}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
