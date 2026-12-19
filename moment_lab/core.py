"""Exact small-scale simulation of second/third moment subset sums over F_q.

Reference: Liu, Wu, Zhou, "The second and third moment subset sums over
finite fields with applications to coding theory", arXiv:2612.28788
(submitted 17 Dec 2026).

For a k-subset I of F_q the j-th power sum is p_j(I) = sum_{x in I} x^j.
N_k(F_q, b, m) counts k-subsets whose first m power sums equal b.
The paper proves, for characteristic >= 5:
  m=2: q >= 13, 4 <= k <= q-4  => every target pair is realised;
  m=3: q >= 19, 6 <= k <= q-6  => every target triple is realised,
and both bounds are sharp in general (Remarks 3.3 and 4.4).

This module enumerates all k-subsets exactly (prime fields, plus GF(25)
for the paper's q=25 sieve case), classifies targets under the affine
group x -> a*x + t, implements the constructive 6-subset form of
Lemma 4.1, Newton identities, and a small Reed-Solomon deep-hole check.
Pure standard library.
"""
from collections import Counter
from itertools import combinations, product
import math
import random


# ---------------------------------------------------------------- fields
class PrimeField:
    """F_p for prime p; elements are ints 0..p-1."""

    def __init__(self, p):
        self.q = p
        self.p = p
        self.elements = list(range(p))

    def add(self, a, b):
        return (a + b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def neg(self, a):
        return (-a) % self.p

    def pow(self, a, e):
        return pow(a, e, self.p)

    def inv(self, a):
        return pow(a, -1, self.p)

    def eta(self, a):
        """Quadratic character."""
        if a % self.p == 0:
            return 0
        return 1 if pow(a, (self.p - 1) // 2, self.p) == 1 else -1


class GF25:
    """GF(25) = F5[t]/(t^2 - 2); 2 is a nonsquare mod 5.
    Elements are pairs (a, b) meaning a + b*t."""

    def __init__(self):
        self.q = 25
        self.p = 5
        self.elements = [(a, b) for a in range(5) for b in range(5)]
        self.zero = (0, 0)
        self.one = (1, 0)

    def add(self, x, y):
        return ((x[0] + y[0]) % 5, (x[1] + y[1]) % 5)

    def neg(self, x):
        return ((-x[0]) % 5, (-x[1]) % 5)

    def mul(self, x, y):
        return ((x[0] * y[0] + 2 * x[1] * y[1]) % 5,
                (x[0] * y[1] + x[1] * y[0]) % 5)

    def pow(self, x, e):
        r = self.one
        for _ in range(e):
            r = self.mul(r, x)
        return r

    def inv(self, x):
        # norm a^2 - 2 b^2 in F5*
        n = (x[0] * x[0] - 2 * x[1] * x[1]) % 5
        ni = pow(n, -1, 5)
        return (x[0] * ni % 5, (-x[1]) * ni % 5)

    def eta(self, x):
        if x == self.zero:
            return 0
        return 1 if self.pow(x, 12) == self.one else -1


def power_sums(field, subset, m):
    out = []
    for j in range(1, m + 1):
        s = field.elements[0] if not isinstance(field, PrimeField) else 0
        for x in subset:
            s = field.add(s, field.pow(x, j))
        out.append(s)
    return tuple(out)


def moment_counts(field, k, m):
    """Counter target -> N_k(F_q, target, m), by full enumeration."""
    c = Counter()
    for subset in combinations(field.elements, k):
        c[power_sums(field, subset, m)] += 1
    return c


def coverage(field, k, m):
    c = moment_counts(field, k, m)
    total = field.q ** m
    return {
        "q": field.q, "k": k, "m": m,
        "subsets": math.comb(field.q, k),
        "targets": total,
        "covered": len(c),
        "coverage": len(c) / total,
        "missing": total - len(c),
        "min_count": min(c.values()) if len(c) == total else 0,
        "max_count": max(c.values()),
        "mean_count": math.comb(field.q, k) / total,
        "counts": c,
    }


def missing_targets(field, k, m):
    c = moment_counts(field, k, m)
    return [b for b in product(field.elements, repeat=m) if b not in c]


# ------------------------------------------------- affine-orbit invariants
def invariant_m2(p, k, b):
    """Under x -> a x + t, D = k p2 - p1^2 scales by a^2, so only
    eta(D) (and D = 0) can matter.  Returns that class."""
    b1, b2 = b
    d = (k * b2 - b1 * b1) % p
    if d == 0:
        return 0
    return 1 if pow(d, (p - 1) // 2, p) == 1 else -1


def centered_moments(p, k, b):
    """c2, c3 of the centred subset (mean removed)."""
    b1, b2, b3 = b
    ki = pow(k, -1, p)
    c2 = (b2 - b1 * b1 * ki) % p
    c3 = (b3 - 3 * b1 * b2 * ki + 2 * b1 ** 3 * ki * ki) % p
    return c2, c3


def invariant_m3(p, k, b):
    """Under x -> a x + t: c2 -> a^2 c2, c3 -> a^3 c3.
    Full invariant: (J = c3^2 / c2^3, eta(c2)) when c2 != 0;
    when c2 = 0, the class of c3 in F_p*/(F_p*)^3."""
    c2, c3 = centered_moments(p, k, b)
    if c2 == 0:
        if c3 == 0:
            return ("c2=0", 0)
        g = math.gcd(3, p - 1)
        return ("c2=0", pow(c3, (p - 1) // g, p))
    j = c3 * c3 * pow(c2, -3, p) % p
    eta = 1 if pow(c2, (p - 1) // 2, p) == 1 else -1
    return ("J", j, eta)


def class_counts(p, k, m):
    """Map affine invariant class -> set of N values seen in that class.
    A singleton set per class means N depends only on the invariant."""
    field = PrimeField(p)
    c = moment_counts(field, k, m)
    inv = invariant_m2 if m == 2 else invariant_m3
    groups = {}
    for b in product(range(p), repeat=m):
        groups.setdefault(inv(p, k, b), set()).add(c.get(b, 0))
    return groups


# ------------------------------------------------------- Newton identities
def elementary_symmetric(p, subset):
    """sigma_1..sigma_k of the subset, via the subset polynomial."""
    coeff = [1]
    for x in subset:
        coeff = [coeff[0]] + [
            (coeff[i] - x * coeff[i - 1]) % p if i < len(coeff)
            else (-x * coeff[i - 1]) % p
            for i in range(1, len(coeff) + 1)
        ]
    # coeff[i] = (-1)^i sigma_i
    return tuple(((-1) ** i * coeff[i]) % p for i in range(1, len(coeff)))


def sigma_from_power_sums(p, ps):
    """Newton identities: sigma_1..sigma_m from p_1..p_m (needs p > m)."""
    sig = []
    for j in range(1, len(ps) + 1):
        val = ps[j - 1]
        for i in range(1, j):
            val = (val + ((-1) ** i) * sig[i - 1] * ps[j - i - 1]) % p
        sig.append(((-1) ** (j - 1)) * val * pow(j, -1, p) % p)
    return tuple(sig)


# ------------------------------------------- Lemma 4.1 constructive form
def construct_lemma41(p, b):
    """Search the paper's 6-subset form Y = {-lam+-s1, +-s2, lam+-s3}
    (after centring) for target triple b over F_p.  Lemma 4.1 proves
    success for q >= 179; here we just search all lam, u exactly.
    Returns a sorted 6-subset or None."""
    b1, b2, b3 = b
    mu = b1 * pow(6, -1, p) % p
    bp2 = (b2 - b1 * b1 * pow(6, -1, p)) % p
    bp3 = (b3 - b1 * b2 * pow(2, -1, p) + b1 ** 3 * pow(18, -1, p)) % p
    squares = {}
    for x in range(p):
        squares.setdefault(x * x % p, x)
    for lam in range(1, p):
        big_c = (bp2 * pow(2, -1, p) - 2 * lam * lam) % p
        big_d = bp3 * pow(6 * lam, -1, p) % p
        for u in range(p):
            s2sq = (big_c - big_d - 2 * u) % p
            s3sq = (u + big_d) % p
            if u in squares and s2sq in squares and s3sq in squares:
                s1, s2, s3 = squares[u], squares[s2sq], squares[s3sq]
                y = {(-lam + s1) % p, (-lam - s1) % p, s2, (-s2) % p,
                     (lam + s3) % p, (lam - s3) % p}
                if len(y) == 6:
                    subset = sorted((v + mu) % p for v in y)
                    if power_sums(PrimeField(p), subset, 3) == tuple(b):
                        return subset
    return None


def construct_success_rate(p):
    ok = sum(1 for b in product(range(p), repeat=3)
             if construct_lemma41(p, b) is not None)
    return ok, p ** 3


# ------------------------------------------------- q = 25 sieve constants
def d_k_q25(k):
    """D_k = [z^k] (1-z)^-5 (1-z^5)^-4 from the paper's q=25 case."""
    def binom4(r):
        return math.comb(r, 4) if r >= 4 else 0
    return binom4(k + 4) + 4 * binom4(k - 1) + 10 * binom4(k - 6)


# ------------------------------------------- Reed-Solomon deep-hole check
def rs_distance(p, k, word):
    """Distance from word (list over F_p, length p) to RS_k(F_p):
    p - max agreement with a degree < k polynomial, found by
    interpolating through every k-subset of positions."""
    best = 0
    for pos in combinations(range(p), k):
        # Lagrange interpolation, evaluate everywhere
        agree = 0
        for x in range(p):
            val = 0
            for i, xi in enumerate(pos):
                num, den = 1, 1
                for j, xj in enumerate(pos):
                    if i != j:
                        num = num * (x - xj) % p
                        den = den * (xi - xj) % p
                val = (val + word[xi] * num * pow(den, -1, p)) % p
            if val == word[x]:
                agree += 1
        best = max(best, agree)
    return p - best


def random_subset_hit_rate(p, k, m, target, trials=4000, seed=20261220):
    """Fraction of uniform random k-subsets hitting target (Monte Carlo
    cross-check of the exact count / C(p, k))."""
    rng = random.Random(seed)
    field = PrimeField(p)
    hits = 0
    for _ in range(trials):
        subset = rng.sample(range(p), k)
        if power_sums(field, subset, m) == tuple(target):
            hits += 1
    return hits / trials
