"""15 exact benchmark tables for moment subset sums over F_q.

Run: python3 benchmarks/bench_moment.py
Reference: arXiv:2612.28788 (Liu, Wu, Zhou).
"""
import math
import sys
import time
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from moment_lab.core import (  # noqa: E402
    GF25, PrimeField, centered_moments, class_counts, construct_success_rate,
    coverage, d_k_q25, invariant_m2, missing_targets, moment_counts,
    random_subset_hit_rate, rs_distance,
)


def table(n, title):
    print(f"\n=== Table {n}: {title} ===")


def main():
    t0 = time.time()

    table(1, "m=2 coverage by (q,k): covered/q^2, min count")
    for q in (5, 7, 11, 13, 17, 19, 23, 29):
        cells = []
        for k in range(2, q - 1):
            if math.comb(q, k) > 600000:
                cells.append(f"k{k}:--")
                continue
            r = coverage(PrimeField(q), k, 2)
            cells.append(f"k{k}:{r['coverage']:.3f}/{r['min_count']}")
        print(f"q={q:2d} " + " ".join(cells))

    table(2, "m=3 coverage by (q,k)")
    for q in (11, 13, 17, 19, 23, 29):
        cells = []
        for k in range(2, q - 1):
            if math.comb(q, k) > 600000:
                cells.append(f"k{k}:--")
                continue
            r = coverage(PrimeField(q), k, 3)
            cells.append(f"k{k}:{r['coverage']:.3f}/{r['min_count']}")
        print(f"q={q:2d} " + " ".join(cells))

    table(3, "Sharpness witnesses (Remarks 3.3 / 4.4)")
    for q, k, m in [(11, 4, 2), (17, 3, 2), (17, 14, 2), (17, 6, 3),
                    (19, 5, 3), (19, 14, 3)]:
        c = moment_counts(PrimeField(q), k, m)
        zero = tuple([0] * m)
        print(f"q={q} k={k} m={m}: N(zero target)={c.get(zero, 0)} "
              f"missing={q ** m - len(c)}/{q ** m}")

    table(4, "Structure of missing targets at the boundary")
    for q, k, m in [(11, 4, 2), (17, 3, 2), (23, 3, 2), (17, 6, 3),
                    (23, 5, 3)]:
        miss = missing_targets(PrimeField(q), k, m)
        if m == 2:
            desc = f"all D=k*p2-p1^2=0: {all(invariant_m2(q,k,b)==0 for b in miss)}"
        else:
            desc = ("all centred (c2,c3)=(0,0): "
                    f"{all(centered_moments(q,k,b)==(0,0) for b in miss)}")
        print(f"q={q} k={k} m={m}: missing={len(miss)} ({desc})")

    table(5, "m=2 multiplicity by affine class eta(D)")
    for q, k in [(11, 4), (13, 3), (13, 4), (17, 5), (23, 6), (29, 6)]:
        g = class_counts(q, k, 2)
        print(f"q={q} k={k}: " + ", ".join(
            f"eta={c}:{sorted(v)}" for c, v in sorted(g.items())))

    table(6, "m=3 multiplicity by affine invariant (J, eta(c2)) / c2=0 class")
    for q, k in [(17, 6), (19, 6), (23, 6), (29, 5)]:
        g = class_counts(q, k, 3)
        vals = sorted(next(iter(v)) for v in g.values())
        print(f"q={q} k={k}: classes={len(g)} uniform-in-class="
              f"{all(len(v)==1 for v in g.values())} "
              f"class counts min={vals[0]} max={vals[-1]} all={vals}")

    table(7, "Mean vs min count (Poisson heuristic gap)")
    for q, k, m in [(13, 4, 2), (17, 4, 2), (19, 6, 3), (23, 6, 3),
                    (29, 5, 3), (17, 6, 3)]:
        r = coverage(PrimeField(q), k, m)
        print(f"q={q} k={k} m={m}: mean={r['mean_count']:.2f} "
              f"min={r['min_count']} max={r['max_count']} "
              f"missing={r['missing']}")

    table(8, "Complement symmetry N_{q-k}(-b) = N_k(b), mismatches")
    for q, k, m in [(17, 5, 3), (19, 6, 3), (23, 6, 2)]:
        c = moment_counts(PrimeField(q), k, m)
        cc = moment_counts(PrimeField(q), q - k, m)
        bad = sum(1 for b in product(range(q), repeat=m)
                  if c.get(b, 0) != cc.get(tuple((-x) % q for x in b), 0))
        print(f"q={q} k={k} m={m}: mismatches={bad}/{q ** m}")

    table(9, "Lemma 4.1 constructive 6-subset form: success by q")
    for q in (13, 17, 19, 23, 29, 31):
        ok, tot = construct_success_rate(q)
        print(f"q={q}: {ok}/{tot} = {ok/tot:.4f} "
              f"(proof needs q>=179)")

    table(10, "q=25 sieve constants D_k and margin C(25,k)-624 D_k")
    for k in range(6, 13):
        print(f"k={k}: D_k={d_k_q25(k)} margin="
              f"{math.comb(25,k)-624*d_k_q25(k)}")

    table(11, "GF(25) m=2 exact coverage (non-prime field)")
    for k in (3, 4, 5, 6):
        r = coverage(GF25(), k, 2)
        print(f"k={k}: covered={r['covered']}/625 min={r['min_count']} "
              f"max={r['max_count']}")

    table(12, "First full-coverage k (smallest k<=q/2) vs theorem bound")
    for m, bound in [(2, 4), (3, 6)]:
        for q in (11, 13, 17, 19, 23, 29, 31):
            first = None
            for k in range(2, q // 2 + 1):
                if math.comb(q, k) > 900000:
                    break
                if coverage(PrimeField(q), k, m)["missing"] == 0:
                    first = k
                    break
            print(f"m={m} q={q}: first full k={first} "
                  f"(theorem guarantees from k={bound} when q large enough)")

    table(13, "m=4 exploration (pattern 2m): coverage")
    for q, k in [(23, 6), (23, 7), (23, 8), (29, 7), (29, 8)]:
        if math.comb(q, k) > 1600000:
            print(f"q={q} k={k}: skipped (too many subsets)")
            continue
        r = coverage(PrimeField(q), k, 4)
        print(f"q={q} k={k}: coverage={r['coverage']:.4f} "
              f"missing={r['missing']}/{q**4} min={r['min_count']} "
              f"mean={r['mean_count']:.2f}")

    table(14, "RS deep holes over F_13: distance of x^k and x^(k+1) words")
    for k in (4, 5, 6):
        for deg in (k, k + 1):
            word = [pow(x, deg, 13) for x in range(13)]
            print(f"RS_{k}: deg={deg} distance={rs_distance(13,k,word)} "
                  f"(covering radius q-k={13-k})")

    table(15, "Monte Carlo hit rate vs exact N/C(q,k)")
    for q, k, m, target in [(19, 6, 3, (0, 0, 0)), (23, 6, 2, (1, 2)),
                            (17, 4, 2, (0, 0))]:
        c = moment_counts(PrimeField(q), k, m)
        exact = c.get(target, 0) / math.comb(q, k)
        mc = random_subset_hit_rate(q, k, m, target)
        print(f"q={q} k={k} m={m} target={target}: exact={exact:.5f} "
              f"mc={mc:.5f}")

    print(f"\nTotal: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
