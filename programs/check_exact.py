"""Exact checks for the paper "Essential self-adjointness of the Bianchi I evolution operator in loop quantum cosmology".

Rational and Gaussian-rational arithmetic only, standard library only, about two seconds.
The program tests the algebraic identities used in the proofs, on finitely many cases. It does not prove the theorems.
The last line is RESULT ALL CHECKS PASSED if every check passes; otherwise the program stops with an error.
"""
from fractions import Fraction as F
import random
import sys

random.seed(5)
problems = 0


def report(name, ok, detail):
    global problems
    if not ok:
        problems += 1
    print(("ok      " if ok else "FAILED  ") + name + ": " + detail)


def sgn(x):
    return (x > 0) - (x < 0)


class G:
    """Gaussian rational number a + ib."""
    __slots__ = ("a", "b")

    def __init__(s, a, b=0):
        s.a = F(a)
        s.b = F(b)

    def __add__(s, o):
        o = o if isinstance(o, G) else G(o)
        return G(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return G(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, G) else G(o)))

    def __rsub__(s, o):
        return G(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, G) else G(o)
        return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def c(s):
        return G(s.a, -s.b)

    def n2(s):
        return s.a ** 2 + s.b ** 2

    def inv(s):
        n = s.n2()
        return G(s.a / n, -s.b / n)

    def __eq__(s, o):
        o = o if isinstance(o, G) else G(o)
        return s.a == o.a and s.b == o.b


def unit():
    """A random point of the unit circle with rational coordinates."""
    p, q = random.randint(-9, 9), random.randint(1, 9)
    d = p * p + q * q
    return G(F(q * q - p * p, d), F(2 * p * q, d))


class Char:
    """A homomorphism from the positive rationals to the unit circle, with random exact values at the primes."""

    def __init__(s):
        s.t = {}
        s.known = {}

    def __call__(s, x):
        x = abs(F(x))
        if x in s.known:
            return s.known[x]
        r = G(1)
        for n, conj in ((x.numerator, 0), (x.denominator, 1)):
            p = 2
            while n > 1:
                if p * p > n:
                    p = n
                while n % p == 0:
                    if p not in s.t:
                        s.t[p] = unit()
                    r = r * (s.t[p].c() if conj else s.t[p])
                    n //= p
                p += 1
        s.known[x] = r
        return r


# ---------------------------------------------------------------------------------------------------------------------------
# A. Equation (3.35) with (3.36), (3.37) of arXiv:0903.3397, as printed, with absolute values on the arguments.
#    Only the bracket; the square roots of v are removed. row(l1,l2,v) -> {(l1',l2',v'): coefficient}
def row335(l1, l2, v, shift=2):
    out = {}

    def add(c, x, y, w):
        k = (abs(x), abs(y), abs(w))
        out[k] = out.get(k, 0) + c
    for s in (1, -1):
        c = v + shift * s
        if v + 2 * s == 0:
            continue                                    # the factor v-2 vanishes
        a, b = F(v + 4 * s) / (v + 2 * s), F(v + 2 * s) / v
        if v + 4 * s != 0:                              # the factor sqrt|v-4| removes v'=0
            for x, y in ((a, b), (a, 1), (b, a), (b, 1), (1, b), (1, a)):
                add(c, x * l1, y * l2, v + 4 * s)
        for x, y in ((b, 1 / b), (b, 1), (1 / b, b), (1 / b, 1), (1, 1 / b), (1, b)):
            add(-c, x * l1, y * l2, v)
    return out


def rows(start, depth, row):
    seen, front, R = {start}, [start], {}
    for _ in range(depth):
        new = []
        for p in front:
            R[p] = row(p)
            for q in R[p]:
                if q not in seen:
                    seen.add(q)
                    new.append(q)
        front = new
    return R


def asymmetric(R):
    """number of tested entries, and the list of entries that differ from the transposed entry"""
    total, bad = 0, []
    for p in R:
        for q, c in R[p].items():
            if q in R:
                total += 1
                if R[q].get(p, 0) != c:
                    bad.append((p, q, c, R[q].get(p, 0)))
    return total, bad


one = F(1)
total, bad = 0, 0
for v in (4, 2, 8):
    n, b = asymmetric(rows((one, one, F(v)), 3, lambda p: row335(*p)))
    total += n
    bad += len(b)
report("A1 (3.35) is symmetric in the sectors eps = 0 and eps = 2", bad == 0 and total == 5364,
       "%d matrix entries, %d differences" % (total, bad))

okA2, txt = True, []
for eps in (F(1, 2), F(1), F(3, 2), F(7, 5)):
    n, b = asymmetric(rows((one, one, eps), 3, lambda p: row335(*p)))
    links = {tuple(sorted((x[0][2], x[1][2]))) for x in b}
    # the coefficient belonging to v -> v' is (v-2) times the number of the six terms that lead to the same point
    signs = all(x[2] == -x[3] and sgn(x[2]) == sgn(x[0][2] - 2) for x in b)
    okA2 = okA2 and links == {(eps, 4 - eps)} and signs
    txt.append("eps = %s: only v = %s <-> %s" % (eps, eps, 4 - eps))
report("A2 in the other sectors the printed operator has one link with opposite signs", okA2, "; ".join(txt))

n, b = asymmetric(rows((one, one, F(4)), 3, lambda p: row335(*p, shift=1)))
report("A3 control: with the wrong coefficient v+1, v-1 the test must find differences", len(b) > 0,
       "%d of %d entries differ" % (len(b), n))


# ---------------------------------------------------------------------------------------------------------------------------
# B. The operator (3.19)-(3.21) on all of R^3. sum over ordered pairs i != j of  sin_i sgn_i |V| sgn_j sin_j
def shifted(l, i, s):
    m = list(l)
    j, k = [x for x in range(3) if x != i]
    m[i] = l[i] + s * sgn(l[i]) / (l[j] * l[k])
    return tuple(m)


def vol(l):
    return abs(l[0] * l[1] * l[2])


def row321(l):
    out = {}
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            for s in (1, -1):
                m = shifted(l, i, s)
                if m[i] == 0:
                    continue
                f = s * sgn(m[i]) * vol(m) * sgn(m[j])
                for t in (1, -1):
                    q = shifted(m, j, t)
                    if q[j] == 0:
                        continue
                    out[q] = out.get(q, 0) + f * t
    return out


mis = 0
for _ in range(60):
    l1, l2 = F(random.randint(1, 9), random.randint(1, 9)), F(random.randint(1, 9), random.randint(1, 9))
    v = F(4 * random.randint(1, 30)) if random.random() < .5 else F(random.randint(1, 60), 7) + 3
    r = {}
    for q, c in row321((l1, l2, v / (2 * l1 * l2))).items():
        k = (abs(q[0]), abs(q[1]), 2 * vol(q))
        r[k] = r.get(k, 0) + 2 * c
    mis += {k: c for k, c in row335(l1, l2, v).items() if c} != {k: c for k, c in r.items() if c}
report("B1 (3.21) on reflection symmetric states gives (3.35)", mis == 0, "60 random points, %d differences" % mis)

res = {v: asymmetric(rows((one, one, F(v) / 2), 3, row321)) for v in (F(4), F(2), F(1, 2))}
report("B2 (3.21) on R^3 is symmetric for v = 4 and v = 2, and not for v = 1/2",
       not res[F(4)][1] and not res[F(2)][1] and len(res[F(1, 2)][1]) > 0,
       ", ".join("v = %s: %d entries, %d differences" % (v, r[0], len(r[1])) for v, r in res.items()))

# ---------------------------------------------------------------------------------------------------------------------------
# C. The fibre formula, equation (4) of the paper: e_m = (chi1(m), chi2(m), 1)
c1, c2 = Char(), Char()


def e(m):
    return (c1(m), c2(m), G(1))


def ip(x, y):
    return sum((a.c() * b for a, b in zip(x, y)), G(0))


def g(x, k, y):
    return ip(x, k) * ip(k, y) - ip(x, y)


V = [F(4 * n) for n in range(1, 60)] + [F(4 * n + 2) for n in range(0, 40)] + [F(4 * n) + F(1, 3) for n in range(1, 30)]
bad = wrong = 0
for v in V:
    m = v / 2
    lit = {}
    for (x, y, w), c in row335(one, one, v).items():
        lit[w] = lit.get(w, G(0)) + c1(x) * c2(y) * c
    new = {v + 4: g(e(m), e(m + 1), e(m + 2)) * (v + 2)}
    diag = g(e(m), e(m + 1), e(m)) * (v + 2)
    if v != 2:
        diag = diag + g(e(m), e(m - 1), e(m)) * (v - 2)
    new[v] = -1 * diag
    if v > 4:
        new[v - 4] = g(e(m), e(m - 1), e(m - 2)) * (v - 2)
    bad += any(not (lit.get(w, G(0)) == new[w]) for w in new)
    wrong += not (lit[v + 4] == ip(e(m), e(m + 1)) * ip(e(m + 1), e(m + 2)) * (v + 2))
report("C1 the fibre formula agrees with the six-term sums", bad == 0, "%d values of v, %d differences" % (len(V), bad))
report("C2 control: without the term <e_(k-1),e_(k+1)> the formula must be wrong", wrong > 0,
       "wrong for %d of %d values" % (wrong, len(V)))

# ---------------------------------------------------------------------------------------------------------------------------
# D. Transfer matrices, Delta, trace formula, frequencies
bad = count = wrong = 0
for v in range(8, 240, 4):
    m = v // 2
    k = m + 1
    x, o, y, pz, pe = e(m), e(m + 1), e(m + 2), e(m - 1), e(m - 2)
    al, be, b = g(x, o, x), g(y, o, y), g(x, o, y)
    be0, b0 = g(x, pz, x), g(pe, pz, x)
    f0, f1 = unit() * 3, unit() * F(2, 5)                                       # phi(m-2), phi(m)
    f2 = ((al * f1) * k + (be0 * f1) * (k - 2) - (b0.c() * f0) * (k - 2)) * (b * k).inv()
    eta = be0 * f1 - b0.c() * f0
    D = al * be - G(b.n2())
    n0 = (al * f1 + eta * F(k - 2, k)) * b.inv()
    n1 = (D * f1 + be * eta * F(k - 2, k)) * b.inv()
    tests = [n0 == f2, n1 == be * f2 - b.c() * f1, al.b == 0, be.b == 0]
    q = e(random.randint(3, 99))
    al2, be2, b2 = g(x, q, x), g(y, q, y), g(x, q, y)
    D2 = al2 * be2 - G(b2.n2())
    tr = be2 * al - D + al2 * be - D2
    tests.append(tr == G(b.n2() + b2.n2()) - (al - al2) * (be - be2))
    wrong += not (tr == G(b.n2() + b2.n2()) + (al - al2) * (be - be2))
    # the special choice e = x, e' = y in Lemma 7
    ax, bx, bbx, ay, by, bby = g(x, x, x), g(y, x, y), g(x, x, y), g(x, y, x), g(y, y, y), g(x, y, y)
    gam2 = ip(x, y).n2()
    lhs = by * ax - (ax * bx - G(bbx.n2())) + ay * bx - (ay * by - G(bby.n2()))
    tests.append(lhs == G(8 * gam2 + (9 - gam2) ** 2) and bbx.n2() == 4 * gam2 and bby.n2() == 4 * gam2)
    X, Y, W = ip(x, o).n2(), ip(y, o).n2(), ip(x, o) * ip(o, y) * ip(y, x)
    tests.append(D == G(9 - gam2 - 3 * X - 3 * Y) + W + W.c())
    z = [a * b_.c() for a, b_ in zip(x, y)]
    ga = sum(z, G(0))
    for i in range(3):
        for j in range(3):
            if i != j:
                l = 3 - i - j
                tests.append(ga * z[j].c() + ga.c() * z[i] == 2 + 2 * z[i] * z[j].c() + z[l] * z[j].c() + z[i] * z[l].c())
    count += len(tests)
    bad += tests.count(False)
report("D1 transfer matrix, real entries, trace formula, formula for Delta, frequencies", bad == 0,
       "%d identities at 58 links, %d differences" % (count, bad))
report("D2 control: the trace formula with the wrong sign must be wrong", wrong > 0, "wrong at %d of 58 links" % wrong)


# ---------------------------------------------------------------------------------------------------------------------------
# E. The formula for the Green function of a cut matrix with 5 state sites. K is the matrix of the bracket acting on phi = sqrt(v) u,
#    so that G(n,n') = -K^(-1)(n,n')/sqrt(v v'). Tested: the squares of the moduli.
def inverse(A):
    n = len(A)
    M = [list(r) + [G(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c].n2() != 0)
        M[c], M[p] = M[p], M[c]
        q = M[c][c].inv()
        M[c] = [t * q for t in M[c]]
        for i in range(n):
            if i != c:
                f = M[i][c]
                M[i] = [s - f * t for s, t in zip(M[i], M[c])]
    return [r[n:] for r in M]


count = bad = 0
for l in (4, 3, 6, 9, 20, 41):
    S = [l + 2 * i for i in range(5)]
    al = {k: g(e(k - 1), e(k), e(k - 1)) for k in range(l - 1, l + 11, 2)}
    be = {k: g(e(k + 1), e(k), e(k + 1)) for k in range(l - 1, l + 11, 2)}
    bb = {k: g(e(k - 1), e(k), e(k + 1)) for k in range(l - 1, l + 11, 2)}
    K = [[G(0)] * 5 for _ in S]
    for i, m in enumerate(S):
        K[i][i] = -1 * (al[m + 1] * (2 * m + 2) + be[m - 1] * (2 * m - 2))
        if i < 4:
            K[i][i + 1] = bb[m + 1] * (2 * m + 2)
        if i > 0:
            K[i][i - 1] = bb[m - 1].c() * (2 * m - 2)
    H = inverse(K)
    L, R = {l - 2: G(0), l: G(1)}, {S[-1] + 2: G(0), S[-1]: G(1)}
    for m in S[:-1]:
        L[m + 2] = ((al[m + 1] * L[m]) * (m + 1) + (be[m - 1] * L[m] - bb[m - 1].c() * L[m - 2]) * (m - 1)) * (bb[m + 1] * (m + 1)).inv()
    for m in reversed(S):
        R[m - 2] = ((be[m - 1] * R[m]) * (m - 1) - (bb[m + 1] * R[m + 2] - al[m + 1] * R[m]) * (m + 1)) * (bb[m - 1].c() * (m - 1)).inv()
    for j in S:
        eL, eR = [be[j - 1] * f[j] - bb[j - 1].c() * f[j - 2] for f in (L, R)]
        w = (L[j] * eR - eL * R[j]).n2() * (2 * (j - 1)) ** 2
        for i1, n1 in enumerate(S):
            for i2, n2 in enumerate(S):
                a, b = min(n1, n2), max(n1, n2)
                count += 1
                bad += H[i1][i2].n2() != L[a].n2() * R[b].n2() / w
report("E1 Green function of cut matrices", bad == 0, "%d identities, %d differences" % (count, bad))

if problems:
    print("RESULT %d CHECKS FAILED" % problems)
    sys.exit(1)
print("RESULT ALL CHECKS PASSED")
