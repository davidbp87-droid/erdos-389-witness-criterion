# Erdős #389 — theory notes

Statement (erdosproblems.com/389, Erdős–Straus): for every n≥1, does there
exist k≥1 with n(n+1)…(n+k−1) ∣ (n+k)…(n+2k−1)? Open; no proof or
disproof known (erdosproblemaday.com/problem/389, checked 2026-12-20).

## Parametrisation
Put a=n−1 and x=n+k−1 (so k=x−a, x>a). The ratio of the second block to
the first is
  R = a!·(2x−a)!/(x!)² = C(2x−a, x)/C(x, a),
and (n,k) is a witness iff D_p := v_p(R) ≥ 0 for every prime p.

## Lemma 1 (Legendre, epsilon form)
For q=p^e, the q-term in Legendre's formula for D_p is
  T_q = ⌊(2x−a)/q⌋ + ⌊a/q⌋ − 2⌊x/q⌋ = ⌊(2r−β)/q⌋,
where r = x mod q and β = a mod q. Hence T_q ∈ {−1,0,1}, and
  T_q = −1  ⟺  2(x mod q) < a mod q,
  T_q = +1  ⟺  2(x mod q) ≥ q + (a mod q).
D_p = Σ_{e≥1, p^e≤2x−a} T_{p^e}; in particular |D_p| ≤ log_p(2x−a)+1.

Proof: write x=uq+r, a=αq+β. Then ⌊(2x−a)/q⌋=2u−α+⌊(2r−β)/q⌋,
⌊a/q⌋=α, ⌊x/q⌋=u. ∎

## Lemma 2 (candidate primes; finite check)
If D_p < 0 then p divides x−r for some integer r with 0 ≤ r < a/2.
Consequently, to check whether (n,k) is a witness it suffices to factor
the ⌈a/2⌉ numbers x, x−1, …, x−⌊(a−1)/2⌋ and evaluate D_p at their
prime divisors. (Used in verify.c; brute-force validated for a≤30,
x<3000: 20,883,215 pairs (a,x,p), no violation.)

Proof: D_p<0 forces some T_{p^e}=−1, i.e. 2(x mod p^e) < a mod p^e ≤ a.
So r:=x mod p^e satisfies r<a/2 and p^e ∣ x−r, hence p ∣ x−r. ∎

## Corollary 3 (necessary condition)
If p>a, p ∣ x−r for some r<a/2, and p>√(2x−a), then D_p=−1: not a
witness. Hence every prime factor p>a of every x−r (r<a/2) satisfies
p≤√(2x−a). In particular no x−r (r<a/2) is prime >a, and none is a
small factor times a prime >√(2x−a).

Proof: e=1 term is −1 by Lemma 1 (β=a, x mod p=r<a/2); e≥2 terms are
absent since p²>2x−a. For the "in particular": if x−r=p>a were prime,
the bound just proved gives p²≤2x−a=2p+2r−a<2p (using 2r<a), so p<2,
contradicting p>a≥1. ∎

This explains the huge minimal k: x must avoid large prime factors in
all of x, x−1, …, x−⌊(a−1)/2⌋ simultaneously. For a≤2 (n≤3) only r=0
occurs, which is why the Dec 2026 preprints (x a product of r≥3 distinct
odd primes, k=x−n+1) can work there: the only obstructions are p∣x.

## Lemma 4 (compensation)
Let p>a/2, suppose p ∣ x−r with r<a/2 and v_p(x−r)=1. Then
T_{p^e} ≥ 0 for all e≥2. If moreover p>a and ((x−r)/p mod p) > p/2,
then T_{p²}=+1, cancelling T_p=−1, so D_p≥0.

Proof: for e≥2, x mod p^e = r + p·s_e with s_e=((x−r)/p) mod p^{e−1}.
v_p(x−r)=1 gives s_e≥1, so x mod p^e ≥ p+r > a/2 ≥ (a mod p^e)/2,
hence T_{p^e}≠−1 by Lemma 1. For e=2: s_2>p/2 with s_2 an integer
gives 2s_2≥p+1, and p>a>2r gives p+2r>a; hence
2(x mod p²)=2r+2ps_2 ≥ 2r+p(p+1) = p²+(p+2r) > p²+a,
i.e. T_{p²}=+1 by Lemma 1. ∎

## Lemma 5 (killing small primes by congruence)
Let Q_a = ∏_{p≤a} p^{e_p} where e_p is minimal with p^{e_p}>a.
If x ≡ −1 (mod Q_a) then D_p≥0 for every prime p≤a.

Proof: fix p≤a, q=p^e. If e≤e_p, x mod q=q−1 and
T_q=⌊(2q−2−β)/q⌋∈{0,1} since β=a mod q≤q−1. If e>e_p, x mod q is
congruent to −1 mod p^{e_p}, so x mod q ≥ p^{e_p}−1 ≥ a > β/2, hence
T_q≠−1. ∎

## Theorem 6 (sufficient criterion)
Let a≥1, x>a, x≡−1 mod Q_a. Suppose that for every r with 0≤r<a/2 and
every prime p>a dividing x−r: v_p(x−r)=1, p≤√(2x−a), and
((x−r)/p mod p)>p/2. Then (n,k)=(a+1,x−a) is a witness for #389.

Proof: p≤a by Lemma 5; p>a not dividing any x−r (r<a/2) by Lemma 2;
p>a dividing some x−r by Lemma 4. ∎

Remark: Theorem 6 is very restrictive and we know of **no instance
with a≥5** (a search over x<5·10⁶ found none; Q_a grows fast, e.g.
Q_11=64,033,200). It should be read as a clean sufficient criterion,
not as a source of new witnesses beyond a≤4.

Remark: the quotient condition can be weakened (higher terms T_{p^e},
e≥3, can also compensate), and p≤√(2x−a) is necessary by Corollary 3
when p>a. So Theorem 6 is close to a characterisation; the remaining
difficulty is purely existential: producing x≡−1 mod Q_a such that all
x−r (r<a/2) have only balanced, squarefree large prime factors with
large quotients mod p. This is a simultaneous almost-prime / sieve
problem in the values of ⌈a/2⌉ linear polynomials. Heuristically such x
have density about (log x)^{−c·a}, consistent with minimal k growing
roughly exponentially in n (k₁₈≈2.6·10⁸, k₂₈≈1.8·10¹³), but I do not
have a proof of existence for general a, nor for infinite families
such as n prime or n−1 a prime power. For n−1=q^s the prime q itself is
mild (T_{q^e}≥0 for e≤s since a mod q^e=0), but all other primes behave
as in general; no shortcut was found.

## Polynomial family experiment (a=3,4)
x=u⁴+u²+1=(u²+u+1)(u²−u+1), x−1=u²(u²+1): both x and x−1 automatically
satisfy Corollary 3's size condition. Numerically (exact D_p via
Lemma 2), for u∈[2,3000] (u=1 gives x=3≤a, invalid), 405 values of u
give witnesses for a=3 and 410 for a=4 (first u=12 both). This shows the compensation conditions are not rare
once factorisation is forced, but proving infinitely many good u (let
alone generalising to r≥2, where x−2=u⁴+u²−1 does not factor) remains
open here. No new infinite family is claimed.

## Relation to prior work (novelty statement)

This note is a self-contained elementary formulation of the witness
criterion for #389; it is not claimed as a new advance towards a
solution, and the general existence question remains open.

- Lemma 1 is the standard Legendre/Kummer carry form.
- The Lemma 2 reduction to factoring ⌈a/2⌉ numbers x−r (r<a/2) was
  already observed in the erdosproblemaday write-up for #389
  (https://www.erdosproblemaday.com/problem/389, e.g. checking only
  15 numbers for n=30 against a carry-counting rule), and is implicit
  in the digit-sum criterion of M. Ulas, "On a problem of Erdős and
  Straus", Int. J. Number Theory 9 (2013), 583–599 (with an appendix
  by A. Schinzel; witnesses up to n=20), as well as in the screens
  used for Erdős #396.
- Corollary 3 is the standard large-prime-factor obstruction.
- For the compensation lemma (Lemma 4), the small-prime congruence
  (Lemma 5) and the sufficient criterion (Theorem 6) as a package, we
  are not aware of this exact formulation appearing in the literature;
  that is the strongest novelty claim made here. (We could not read
  the full text of Ulas 2013, which is paywalled.)
- The Dec 2026 preprints on n=2,3 (Zenodo 24721336, 24762814) use
  x a product of distinct odd primes and do not contain the general-a
  package above.
