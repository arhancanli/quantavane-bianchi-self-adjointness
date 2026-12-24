"""NUMERICAL ILLUSTRATION. Floating point, sampled. Nothing here is a proof, and no theorem of the paper uses these numbers.

It shows the size of the products of transfer matrices at energy zero, which decides between the limit point and the limit circle case:
1. for independent random phases;
2. for one random completely multiplicative function chi (random values at the primes), along the sector eps = 0;
3. for the smooth characters chi_1(x) = x^(0.7 i), chi_2(x) = x^(0.21 i), which belong to the continuous measure of Theorem 2.
||Q|| is here the Euclidean norm of the matrix entries. Needs numpy. About a second.
"""
import numpy as np

rng = np.random.default_rng(3)


def ip(x, y):
    return (x.conj() * y).sum(-1)


def matrices(x, o, y, k=None):
    """real transfer matrices R_k, times D_k if k is given; x, y the state vectors, o the link vector"""
    al, be = abs(ip(x, o)) ** 2 - 3, abs(ip(y, o)) ** 2 - 3
    b = abs(ip(x, o) * ip(o, y) - ip(x, y))
    d = 1. if k is None else (k - 2.) / k
    one = np.ones_like(al)
    return np.stack([np.stack([al, one * d], -1), np.stack([al * be - b * b, be * d], -1)], -2) / b[..., None, None]


print("NUMERICAL ILLUSTRATION, not a proof")
S, n = 4000, 60
phases = np.ones((S, 2 * n + 1, 3), complex)
phases[..., :2] = np.exp(2j * np.pi * rng.random((S, 2 * n + 1, 2)))
M = matrices(phases[:, :-2:2], phases[:, 1::2], phases[:, 2::2])
Q, lg = np.tile(np.eye(2), (S, 1, 1)), np.zeros(S)
for k in range(n):
    Q = M[:, k] @ Q
    s = np.sqrt((Q * Q).sum(axis=(1, 2)))
    lg += np.log(s)
    Q /= s[:, None, None]
    if k + 1 in (10, 20, 60):
        print("1  independent phases, %2d links: mean of log||Q|| per link %.3f, log of the mean of 1/||Q|| per link %.3f"
              % (k + 1, lg.mean() / (k + 1), np.log(np.exp(-lg).mean()) / (k + 1)))

top = 8010
spf = np.zeros(top + 1, int)
for p in range(2, top + 1):
    if spf[p] == 0:
        spf[p::p] = np.where(spf[p::p] == 0, p, spf[p::p])


def random_chi():
    q, c = np.exp(2j * np.pi * rng.random(top + 1)), np.ones(top + 1, complex)
    for m in range(2, top + 1):
        c[m] = c[m // spf[m]] * q[spf[m]]
    return c


def growth(name, chi1, chi2):
    E = np.stack([chi1, chi2, np.ones(top + 1)], -1)
    m = np.arange(1000, 8002, 2)
    M = matrices(E[m], E[m + 1], E[m + 2], (m + 1.))
    Q, lg, out = np.eye(2), 0., []
    for a, A in zip(m, M):
        Q = A @ Q
        s = np.sqrt((Q * Q).sum())
        Q /= s
        lg += np.log(s)
        if a + 2 in (1100, 2000, 4000, 8000):
            out.append("%d: %.1f" % (a + 2, lg))
    print(name + ", log||Q|| for the links from m = 1000 up to m = " + ", ".join(out))


for _ in range(3):
    growth("2  random multiplicative chi", random_chi(), random_chi())
x = np.arange(top + 1.)
x[0] = 1
growth("3  smooth characters        ", x ** .7j, x ** .21j)
print("   for comparison: 2 log m at m = 8000 is %.1f" % (2 * np.log(8000)))
print("RESULT ILLUSTRATION FINISHED")
