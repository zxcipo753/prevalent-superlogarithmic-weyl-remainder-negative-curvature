#!/usr/bin/env python3
"""Finite checks for the wave packet argument. Python >= 3.8, stdlib only.

Run with python3 -IB -W error verify.py. No data files are needed.
Exact rational and integer checks except for the periodic Fourier experiment.
This is not a formal verification of the manifold estimates or theorem.
"""
import cmath
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from random import Random

counts = Counter()
rng = Random(327013)


def check(group, condition, detail=None):
    if not condition:
        raise AssertionError((group, detail))
    counts[group] += 1


def det(a):
    a = [list(map(F, row)) for row in a]
    v = F(1)
    for k in range(len(a)):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            v = -v
            a[k], a[pivot] = a[pivot], a[k]
        v *= a[k][k]
        for i in range(k + 1, len(a)):
            w = a[i][k] / a[k][k]
            if w:
                for l in range(k, len(a)):
                    a[i][l] -= w * a[k][l]
    return v


def geometry():
    # Arbitrary positive block-tridiagonal Hessians. Eliminate all scalar
    # interior coordinates by Gaussian elimination, without determinant pivots
    # on the RHS of the test. Mixed blocks need not be symmetric.
    for d, m in product(range(1, 4), range(1, 8)):
        for trial in range(5):
            n = (m+1)*d
            big = [[F(0) for _ in range(n)] for _ in range(n)]
            rhs = F(1)
            for k in range(m):
                c = [[F((10 if i == l else 0) + rng.randint(-2, 2))
                      for l in range(d)] for i in range(d)]
                rhs *= det(c)
                for i, l in product(range(d), repeat=2):
                    u, v = k*d+i, (k+1)*d+l
                    big[u][v] = big[v][u] = -c[i][l]
            for i in range(n):
                big[i][i] = 3+sum(abs(a) for a in big[i])
            h = [row[d:-d] for row in big[d:-d]]
            for i in range(d, n-d):
                keep = list(range(d)) + list(range(i+1, n))
                for u in keep:
                    if big[u][i]:
                        v = big[u][i]/big[i][i]
                        for l in keep:
                            big[u][l] -= v*big[i][l]
            mixed = [[-x for x in row[-d:]] for row in big[:d]]
            check("mixed determinant (5)", det(mixed)*det(h) == rhs, (d, m, trial))

    # Hyperbolic transverse Jacobi equation on unequal pieces of lengths
    # k log(2). Dirichlet-to-Neumann entries are coth and -csch.
    def sinh(k):
        return F(4**k-1, 2**(k+1))

    def coth(k):
        return F(4**k+1, 4**k-1)

    for m in range(1, 12):
        for _ in range(12):
            ks = [rng.randint(1, 6) for _ in range(m)]
            h = [[F(0)]*(m-1) for _ in range(m-1)]
            for i in range(m-1):
                h[i][i] = coth(ks[i])+coth(ks[i+1])
                if i:
                    h[i][i-1] = h[i-1][i] = -1/sinh(ks[i])
            check("hyperbolic Jacobi gluing",
                  det(h)*math.prod(sinh(k) for k in ks) == sinh(sum(ks)), ks)
            for d in range(2, 8):
                ratio = (F(2**sum(ks), 1)/sinh(sum(ks)))**(d-1)
                check("constant curvature weights (4)",
                      2**(d-1) <= ratio <= F(8, 3)**(d-1))


def independent_sources():
    # A target may meet one other source, or no source (-1). Test the
    # directed-graph selection including two-cycles, hubs and triangles.
    for n in range(1, 7):
        for arrows in product(*[[j for j in range(-1, n) if j != i] for i in range(n)]):
            adj = [set() for _ in arrows]
            for i, j in enumerate(arrows):
                if j >= 0:
                    adj[j].add(i)
                    adj[i].add(j)
            left, chosen = set(range(n)), set()
            while left:
                i = min(left, key=lambda x: (len(left & adj[x]), x))
                chosen.add(i)
                left -= adj[i] | {i}
            check("disjoint source extraction",
                  3*len(chosen) >= n and all(arrows[i] not in chosen for i in chosen),
                  arrows)


def copy_weights():
    # Bit sets enumerate ALL binary tracks of length 12 in parallel.
    # Each deleted length-2 word must copy a retained ordered pair.
    # Different targets may overlap or coincide. This tests the count
    # per fixed record, not the geometric construction of records.
    n = 12
    full = (1 << (1 << n)) - 1
    bits = [sum(1 << v for v in range(1 << n) if v & (1 << j)) for j in range(n)]
    for k in range(1, 4):
        for src in combinations(range(0, n, 2), k):
            deleted = {i+b for i in src for b in (0, 1)}
            choices = [(a, b) for j in range(n-1) if j not in deleted and j+1 not in deleted
                       for a, b in [(j, j+1), (j+1, j)]]
            masks = [[full ^ ((bits[i] ^ bits[a]) | (bits[i+1] ^ bits[b]))
                      for a, b in choices] for i in src]
            for restrictions in product(*masks):
                allowed = full
                for mask in restrictions:
                    allowed &= mask
                check("deleted blocks, forward and reversed",
                      bin(allowed).count("1") == 1 << (n-2*k), src)

    # Unequal independent letter weights and targets shared by two copies.
    for u in [F(1, 4), F(2, 5), F(1, 2), F(2, 3)]:
        prob = (u, 1-u)
        for order in product([0, 1], repeat=2):
            weight = F(0)
            for retained in product([0, 1], repeat=5):
                deleted = tuple(b for i in order for b in retained[1:4][::1-2*i])
                weight += math.prod(prob[b] for b in retained+deleted)
            check("weighted copy bound", weight <= max(prob)**6)


def word_moments():
    # A finite signed-track analogue. Use 3-letter unoriented windows,
    # and test the Cauchy-Schwarz bound after slicing by repetitions.
    by_trace = defaultdict(Counter)
    words = list(product(range(2), repeat=5))
    for a, b in product(words, repeat=2):
        hits = Counter()
        for w in (a, b):
            for i in range(3):
                block = w[i:i+3]
                hits[min(block, block[::-1])] += 1
        n = sum(value for value in hits.values() if value >= 2)
        by_trace[frozenset(hits)][n] += 1
    check("reversal/list model covers all pairs",
          sum(sum(group.values()) for group in by_trace.values()) == 2**10)
    total = 0
    for n, m in product(range(7), repeat=2):
        rows = [group[n] for group in by_trace.values()]
        cols = [group[m] for group in by_trace.values()]
        edge = sum(a*b for a, b in zip(rows, cols))
        total += edge
        left_degree = max([b for a, b in zip(rows, cols) if a]+[0])
        right_degree = max([a for a, b in zip(rows, cols) if b]+[0])
        check("two-sided degree summation (7)",
              edge**2 <= sum(rows)*sum(cols)*left_degree*right_degree, (n, m))
    check("direct fourth-moment enumeration",
          total == sum(sum(v.values())**2 for v in by_trace.values()))

    # A maximum-degree count can be exponential. Concatenations of a
    # binary de Bruijn cycle in two different orders have full decks.
    def deck(w):
        return {w[i:i+3] for i in range(len(w)-2)}

    for k in range(1, 9):
        family = {"".join(seq) for seq in product(["0001011100", "0001110100"], repeat=k)}
        check("full-deck obstruction", len(family) == 2**k and
              all(len(deck(w)) == 8 for w in family))

    for length in range(2, 13):
        pad = "0"*length
        tiles = [pad+"10"+pad, pad+"11"+pad]
        def windows(word):
            return {word[i:i+length] for i in range(len(word)-length+1)}
        expected = windows(tiles[0]) | windows(tiles[1])
        for m in range(2, 9):
            family = {"".join(v) for v in product(tiles, repeat=m) if len(set(v)) == 2}
            check("growing-window obstruction", len(family) == 2**m-2 and
                  all(windows(w) == expected for w in family), (length, m))


def multiply(a, b, n):
    return [sum(a[i]*b[j-i] for i in range(max(0, j+1-len(b)), min(len(a), j+1)))
            for j in range(n)]


def derivative(a):
    return [i*a[i] for i in range(1, len(a))]


def binomial(x, n):
    result = F(1)
    for k in range(n):
        result *= (x-k)/(k+1)
    return result


def wave_jets():
    # Work at a point on a radial ray. b_l = i^l d_l, d_l real.
    # H=Delta r. W'/W=-H/2. Construct jets from
    # 2 d_l' = d_(l-1)'' + (-H'/2-H^2/4) d_(l-1).
    # Separately differentiate the full two-variable amplitude at fixed
    # t and fixed r and test the original wave equation coefficient.
    order = 9
    size = 2*order+8
    caught_wrong_sign = 0
    for dim in range(2, 12):
        p = F(dim-1, 2)
        for trial in range(5):
            if trial == 0:
                # Curvature -1, y=coth(r), y'=1-y^2 at r=log(2).
                y = [F(5, 3)]
                for k in range(size):
                    y.append(((k == 0)-multiply(y, y, k+1)[k])/(k+1))
                h = [2*p*v for v in y]
            else:
                h = [F(rng.randint(-9, 9), 5) for _ in range(size+1)]
            potential = [-u/2-v/4 for u, v in
                         zip(derivative(h), multiply(h, h, size))]
            w0, w1, w2 = F(1), -h[0]/2, h[0]**2/4-h[1]/2
            jets = [[F(1)]+[F(0)]*(size-1)]
            for l in range(1, order+1):
                prev = jets[-1]
                lap = derivative(derivative(prev))
                source = multiply(potential, prev, len(lap))
                jets.append([F(rng.randint(-9, 9), 7)]+
                            [(v+w)/(2*(i+1)) for i, (v, w) in enumerate(zip(lap, source))])
            f = [F(rng.randint(-7, 7), 3) for _ in range(order+3)]
            last_box = F(0)
            for n in range(order+1):
                at = ar = arr = att = amp = F(0)
                for l in range(n+1):
                    k = n-l
                    coeff = binomial(p-l, k)
                    d0, d1, d2 = jets[l][:3]
                    a = w0*d0
                    b = w1*d0+w0*d1
                    c = w2*d0+2*w1*d1+2*w0*d2
                    amp += coeff*a*f[k]
                    at += coeff*a*f[k+1]
                    att += coeff*a*f[k+2]
                    ar += coeff*(b*f[k]-a*f[k+1])
                    arr += coeff*(c*f[k]-2*b*f[k+1]+a*f[k+2])
                first = 2*(at+ar)+h[0]*amp
                check("radial packet transport (19)-(22)", first+last_box == 0,
                      (dim, trial, n, first, last_box))
                caught_wrong_sign += int(first-last_box != 0)
                last_box = att-arr-h[0]*ar
    check("wrong transport sign rejected", caught_wrong_sign >= 300)


def divide_series(a, b):
    v = []
    for k, coef in enumerate(a):
        v.append((coef-sum(b[i]*v[k-i] for i in range(1, k+1)))/b[0])
    return v


def ibp():
    # f = phase derivative. A monomial is a^(l) prod f^(i) / f^k.
    # Test the combinatorial recursion against ordinary power-series
    # division and differentiation. The numerator derivative count in
    # the proof includes the extra derivative converting f to Phi.
    terms = Counter({(0, (), 0): 1})
    fixtures = []
    for _ in range(8):
        a = [F(rng.randint(-8, 8), 7) for _ in range(13)]
        f = [F(3, 5)]+[F(rng.randint(-5, 5), 11) for _ in range(12)]
        fixtures.append([a, f, a])
    for q in range(13):
        check("sharp IBP denominator (25)",
              max(k for l, multi, k in terms) == 2*q)
        check("IBP coefficient growth",
              sum(abs(v) for v in terms.values()) <= 4**q * math.factorial(q))
        for l, multi, k in terms:
            check("IBP numerator and divisor orders",
                  k == q+len(multi) and l+sum(multi) == q and l+sum(multi)+len(multi) <= 2*q)
        for fixture in fixtures:
            a, f, evolving = fixture
            da = [v*math.factorial(i) for i, v in enumerate(a)]
            df = [v*math.factorial(i) for i, v in enumerate(f)]
            closed = sum(c*da[l]*math.prod(df[i] for i in multi)/f[0]**k
                         for (l, multi, k), c in terms.items())
            check("IBP versus Taylor division", closed == evolving[0], q)
            fixture[2] = derivative(divide_series(evolving, f))
        new = Counter()
        for (l, multi, k), c in terms.items():
            new[l+1, multi, k+1] += c
            new[l, (1,)+multi, k+2] -= (k+1)*c
            for i in range(len(multi)):
                lst = list(multi)
                lst[i] += 1
                new[l, tuple(sorted(lst)), k+1] += c
        terms = new

    for k in range(1, 19):
        # Coefficients of (x+x^2+...)^b count positive compositions.
        base = [0]+[1]*k
        power = [1]+[0]*k
        for b in range(1, k+1):
            power = multiply(power, base, k+1)
            check("composition bound (24)", power[k] == math.comb(k-1, b-1))


def fourier():
    # Finite cyclic DFT experiment. This tests signs, the reflected
    # packet, insertion of a mass-one packet, and jump multiplicities.
    worst = 0.0
    for n in [17, 29, 41]:
        e = [cmath.exp(2j*math.pi*k/n) for k in range(n)]
        r = [math.exp(-min(x, n-x)**2/3.0) for x in range(n)]
        r = [v/sum(r) for v in r]
        f = [sum(v*e[-k*x % n] for x, v in enumerate(r)) for k in range(n)]
        spectrum = [0, 1, 1, 1, 3, 4, 6, 7]
        for nu, t in product(range(n), repeat=2):
            rhs = sum(e[-nu*s % n]*f[s]*sum(2*e[(t-s)*v % n].real for v in spectrum)
                      for s in range(n))/n
            lhs = sum(r[(nu-v) % n]*e[-t*v % n]+r[(nu+v) % n]*e[t*v % n]
                      for v in spectrum)
            err = abs(rhs-lhs)
            worst = max(worst, err)
            check("finite cosine packet (17), floating point", err < 2.e-12)
        # Build two smoothing multipliers flat near 0 and difference / it.
        freq = [k if k <= n//2 else k-n for k in range(n)]
        symbol = [1/(1j*k) if 2 < abs(k) <= 6 else 0 for k in freq]
        d = [sum(symbol[t]*e[t*x % n] for t in range(n))/n for x in range(n)]
        for x in range(n):
            lhs = sum(d[(x-v) % n] for v in spectrum)
            rhs = sum(symbol[t]*e[t*x % n] *
                      sum(sum(r[(nu-v) % n]*e[-t*v % n] for v in spectrum)
                          for nu in range(n)) for t in range(n))/n
            err = abs(rhs-lhs)
            worst = max(worst, err)
            check("finite packet insertion (33)-(34), floating point", err < 2.e-12)
    return worst


def scales():
    for d in range(2, 65):
        p = F(d-1, 2)
        s = d//2+1
        truncation = s+8
        check("Sobolev forcing reserve", 2*s > d and p-truncation+s == p-8)
        check("fourth moment failure exponent", 4*p+1-4*(p+F(1, 3)) == -F(1, 3))
        check("narrow window reserve", d-1-p-F(1, 3) >= F(1, 6))
        check("sharp count reserve (35)", d-1-p-F(1, 3)-F(1, 16) >= F(5, 48))
        check("comparison of volumes", d-4 < d-1)
    check("second moment borderline in dimension two", F(1, 2)+F(1, 2) == 1)
    check("analytic tube nesting",
          F(1, 32) < F(1, 16) < F(1, 12) < F(1, 10) < F(1, 8))
    for n in range(3, 200):
        # j=n^12 avoids numerical fractional powers. The test checks
        # explicit exponent algebra without selecting hidden constants.
        j, J, logT = n**12, n**4, n**3
        check("block and time hierarchy", J == n*logT and J**3 == j)
        check("phase denominator cost (26)", -j+2*(F(j, 8)+J) < -F(5*j, 8))
        check("spatial and tail comparison", 2*J < F(j, 8) and J > logT)


def main():
    geometry()
    independent_sources()
    copy_weights()
    word_moments()
    wave_jets()
    ibp()
    worst = fourier()
    scales()
    for name, n in counts.items():
        print(f"PASS {n:6d}  {name}")
    print(f"PASS {sum(counts.values())} finite checks in {len(counts)} groups")
    print(f"Maximum finite Fourier discrepancy {worst:.3e}")
    print("Scope: identities and finite models only. The analytic theorem is not machine-checked.")


if __name__ == "__main__":
    main()

