"""Checks for the PC-12336 note.  Python 3 + numpy + scipy.   usage: verify.py [A|B|C|D|E] [seconds for C]
I(W) = int_{S^2} prod_j |x - w_j|^2/4 dsigma(x), so B_2(W) = e^N I(W).
A exact : N = 3 and N = 4 formulas, and every identity used in the N = 4 proof (rational arithmetic)
B exact : the exact energy and dipole of the rational N = 11 and N = 13 configurations in config11.txt, config13.txt
C search: multistart minimisation, unconstrained and with sum w_j = 0 imposed (floating point, not a proof)
D search: for N = 5, 6, 7 the multistart minimum equals the bipyramid value I*(N+1) = 2^(3-N)/N, and for N = 8 the source paper's
          antiprism value (floating point)
E exact : at the pentagonal bipyramid (N = 7) the second variation along the latitude modes cos(2 theta_k + a) of the five
          equatorial points vanishes; arithmetic in Q(w), w = exp(i pi/5)
"""
import sys, os, time, random
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))

def dfact(m): return 1 if m <= 0 else m*dfact(m-2)
def exact_I(P):
    """exact integral of prod (1 - x.w)/2 over the sphere: expand and use the moments of x"""
    poly = {(0, 0, 0): Fr(1)}
    for a, b, c in P:
        new = {}
        for (i, j, k), v in poly.items():
            for d, co in (((0, 0, 0), Fr(1, 2)), ((1, 0, 0), -a/2), ((0, 1, 0), -b/2), ((0, 0, 1), -c/2)):
                key = (i+d[0], j+d[1], k+d[2]); new[key] = new.get(key, 0)+v*co
        poly = new
    return sum(v*Fr(dfact(i-1)*dfact(j-1)*dfact(k-1), dfact(i+j+k+1)) for (i, j, k), v in poly.items() if i % 2 == 0 and j % 2 == 0 and k % 2 == 0)

def rpoint(rng):
    u, v = Fr(rng.randint(-60, 60), rng.randint(1, 40)), Fr(rng.randint(-60, 60), rng.randint(1, 40)); s = u*u+v*v
    return (2*u/(s+1), 2*v/(s+1), (s-1)/(s+1))
dot = lambda p, q: sum(x*y for x, y in zip(p, q))
add = lambda *ps: tuple(sum(c) for c in zip(*ps))
sub = lambda p, q: tuple(x-y for x, y in zip(p, q))

def partA():
    rng = random.Random(1)
    # N = 3: I = (1 + sum g/3)/8 ; equilateral great-circle triangle g = -1/2 gives 1/16 (B = e^3/16, as in the source paper)
    for _ in range(20):
        P = [rpoint(rng) for _ in range(3)]; g = [dot(P[i], P[j]) for i in range(3) for j in range(i+1, 3)]
        assert exact_I(P) == (1+sum(g)/3)/8
    assert (1+3*Fr(-1, 2)/3)/8 == Fr(1, 16)
    pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    for _ in range(60):
        P = [rpoint(rng) for _ in range(4)]; G = [[dot(p, q) for q in P] for p in P]; s = add(*P); t = dot(s, s)
        Pp = sum(G[a][b]*G[c][d] for (a, b), (c, d) in pairings); Q = t/6+Pp/15
        assert exact_I(P) == (Fr(1, 3)+Q)/16                                            # formula (1)
        m = [(G[a][b]+G[c][d])/2 for (a, b), (c, d) in pairings]; dd = [G[a][b]-G[c][d] for (a, b), (c, d) in pairings]
        ab = [sub(add(P[a], P[b]), add(P[c], P[d])) for (a, b), (c, d) in pairings]
        assert sum(m) == -1+t/4 and Pp == sum(x*x for x in m)-sum(x*x for x in dd)/4      # (2), (3)
        assert all(dd[k] == dot(s, ab[k])/2 for k in range(3))                            # (4)
        assert sum(dot(v, v) for v in ab) == 16-t                                         # (5)
        L = t/6+(1-t/4)**2/45-t*(16-t)/240
        assert Q >= L and L == Fr(1, 45)+4*t/45+t*t/180                                   # chain and final quadratic
    # tetrahedron: all g = -1/3, s = 0
    assert (Fr(1, 3)+3*Fr(1, 9)/15)/16 == Fr(1, 45)
    print('A N=3 formula and the value 1/16 confirmed; N=4 formula (1), identities (2)-(5) and the bound Q >= 1/45 + 4t/45 + t^2/180 confirmed on 60 random rational configurations')

BAL = {11: -8.320918284425, 13: -10.173363334561}          # best balanced log(I*(N+1)) found by part C (numerical)
def partB():
    for n in (11, 13):
        P = [tuple(Fr(x) for x in l.split()) for l in open(os.path.join(HERE, f'config{n}.txt')) if not l.startswith('#')]
        assert len(P) == n and all(dot(p, p) == 1 for p in P)
        I = exact_I(P); s = add(*P); lf = float(np.log(float(I))+np.log(n+1))
        print(f'B N={n}: exact I = {float(I):.15e}, log B_2 = N + log I = {n+np.log(float(I)):.12f}, |sum w| = {float(dot(s, s))**.5:.6f}; '
              f'log(I*(N+1)) = {lf:.12f}, best balanced value found = {BAL[n]:.12f}, difference = {BAL[n]-lf:.3e}')
        assert lf < BAL[n]-1e-5

def fg(x, N):
    from scipy.special import gammaln
    th = x[:N]; ph = x[N:]; a = np.cos(th/2)+0j; b = np.sin(th/2)*np.exp(1j*ph)
    pre = [np.array([1+0j])]
    for j in range(N): pre.append(np.convolve(pre[-1], [a[j], b[j]]))
    suf = [np.array([1+0j])]
    for j in range(N-1, -1, -1): suf.append(np.convolve(suf[-1], [a[j], b[j]]))
    k = np.arange(N+1); w = np.exp(gammaln(k+1)+gammaln(N-k+1)-gammaln(N+1)); c = pre[-1]; f = (abs(c)**2*w).sum(); gc = 2*w*c.conj()/f
    g = np.zeros(2*N)
    for j in range(N):
        q = np.convolve(pre[j], suf[N-1-j]); A = (gc[:-1]*q).sum(); B = (gc[1:]*q).sum()
        g[j] = (A*(-np.sin(th[j]/2)/2)+B*np.cos(th[j]/2)/2*np.exp(1j*ph[j])).real; g[N+j] = (B*1j*b[j]).real
    return np.log(f), g                     # log f = log(I*(N+1)), f = Bombieri norm^2 of prod (a_j z + b_j)
def pts(x, N): t, p = x[:N], x[N:]; return np.c_[np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)]
def cons(x, N):
    t, p = x[:N], x[N:]; J = np.zeros((3, 2*N))
    J[0, :N] = np.cos(t)*np.cos(p); J[1, :N] = np.cos(t)*np.sin(p); J[2, :N] = -np.sin(t); J[0, N:] = -np.sin(t)*np.sin(p); J[1, N:] = np.sin(t)*np.cos(p)
    return pts(x, N).sum(0), J

def partC(T):
    from scipy.optimize import minimize
    rng = np.random.default_rng(0)
    x = np.r_[np.arccos(rng.uniform(-1, 1, 5)), rng.uniform(0, 2*np.pi, 5)]; P = pts(x, 5)
    assert abs(np.exp(fg(x, 5)[0])/6-float(exact_I([tuple(Fr(v) for v in p) for p in P]))) < 1e-12   # same functional as part A/B
    for n in (4, 10, 11, 12, 13):
        best = (np.inf, 0); bal = np.inf; t0 = time.time(); k = 0
        while time.time()-t0 < T/5:
            x = np.r_[np.arccos(rng.uniform(-1, 1, n)), rng.uniform(0, 2*np.pi, n)]; k += 1
            r = minimize(fg, x, args=(n,), jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=3000))
            if r.fun < best[0]: best = (r.fun, np.linalg.norm(pts(r.x, n).sum(0)))
            r = minimize(fg, x, args=(n,), jac=True, method='SLSQP', options=dict(ftol=1e-14, maxiter=2000),
                         constraints=[dict(type='eq', fun=lambda y: cons(y, n)[0], jac=lambda y: cons(y, n)[1])])
            if r.success and np.linalg.norm(cons(r.x, n)[0]) < 1e-9: bal = min(bal, r.fun)
        print(f'C N={n}: {k} starts; best log(I*(N+1)) {best[0]:.12f} with |sum w| = {best[1]:.2e}; best balanced {bal:.12f}; gap {bal-best[0]:.2e}', flush=True)

def partD():
    from scipy.optimize import minimize
    rng = np.random.default_rng(5)
    for n in (5, 6, 7):
        k = n-2; th = np.r_[0, np.pi, np.full(k, np.pi/2)]; ph = np.r_[0, 0, 2*np.pi*np.arange(k)/k]
        bip = fg(np.r_[th, ph], n)[0]; formula = np.log(2.0**(3-n)/n); assert abs(bip-formula) < 1e-12
        best = min(minimize(fg, np.r_[np.arccos(rng.uniform(-1, 1, n)), rng.uniform(0, 2*np.pi, n)], args=(n,), jac=True, method='BFGS',
                            options=dict(gtol=1e-11, maxiter=4000)).fun for _ in range(150))
        assert best > formula-1e-9
        print(f'D N={n}: bipyramid log(I*(N+1)) = {bip:.12f} = log(2^(3-N)/N); best of 150 random starts {best:.12f}')
    p = np.poly1d([35, -93, 121, -31]); t = [r.real for r in p.r if abs(r.imag) < 1e-12 and 0 < r.real < 1][0]
    cand = np.log((1-t)**4/128+t*(1+t)**2/280)
    best = min(minimize(fg, np.r_[np.arccos(rng.uniform(-1, 1, 8)), rng.uniform(0, 2*np.pi, 8)], args=(8,), jac=True, method='BFGS',
                        options=dict(gtol=1e-11, maxiter=4000)).fun for _ in range(150))
    assert best > cand-1e-9
    print(f'D N=8: antiprism candidate of the source paper log f(t*) = {cand:.12f}; best of 150 random starts {best:.12f}')

# ---- part E: exact arithmetic in Q(w), w = exp(i pi/5), reduced modulo Phi_10(w) = w^4 - w^3 + w^2 - w + 1
def _red(c):
    c = list(c)+[Fr(0)]*max(0, 5-len(c))
    for d in range(len(c)-1, 3, -1):
        a = c[d]; c[d] = Fr(0)
        if a:
            for k, co in zip(range(d-1, d-5, -1), (1, -1, 1, -1)): c[k] += a*co
    return tuple(c[:4])
def _mul(x, y):
    r = [Fr(0)]*7
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y): r[i+j] += a*b
    return _red(r)
def _add(x, y): return tuple(a+b for a, b in zip(x, y))
def _sc(c, x): return tuple(c*a for a in x)
def _wp(k): k %= 10; return _red([Fr(0)]*k+[Fr(1)])
def _conj(x):
    r = (Fr(0),)*4
    for i, a in enumerate(x):
        if a: r = _add(r, _sc(a, _wp(9*i)))
    return r
_Z = (Fr(0),)*4; _ONE = _wp(0)
def second_variation(c):
    """32 * Bombieri norm^2 (degree 7) of zeta * prod_k [(zeta + om_k) + e c_k/2 (zeta - om_k) - e^2 c_k^2/8 (zeta + om_k)],
    om_k = exp(2 pi i k/5) = w^(2k): poles at north and south, equatorial point k moved north by the angle e*c_k (to second order).
    Returns the coefficients of e^0, e^1, e^2."""
    P = [[_ONE, _Z, _Z]]
    for k in range(5):
        om = _wp(2*k); L0 = [om, _ONE]; L1 = [_sc(Fr(-1), om), _ONE]
        fac = [[L0[d], _sc(Fr(1, 2), _mul(c[k], L1[d])), _sc(Fr(-1, 8), _mul(_mul(c[k], c[k]), L0[d]))] for d in range(2)]
        new = [[_Z, _Z, _Z] for _ in range(len(P)+1)]
        for i, p in enumerate(P):
            for j, q in enumerate(fac):
                for a in range(3):
                    for b in range(3-a): new[i+j][a+b] = _add(new[i+j][a+b], _mul(p[a], q[b]))
        P = new
    from math import comb
    tot = [_Z, _Z, _Z]
    for m, p in enumerate(P):
        for a in range(3):
            for b in range(3-a): tot[a+b] = _add(tot[a+b], _sc(Fr(1, comb(7, m+1)), _mul(p[a], _conj(p[b]))))
    return tot
def partE():
    cosm = lambda m, s: [_sc(Fr(1, 2), _add(_wp(2*m*k+s), _wp(-2*m*k-s))) for k in range(5)]     # cos(m theta_k + s pi/5)
    t0 = second_variation([_ONE]*5)
    assert t0[0] == (Fr(2, 7), 0, 0, 0) and t0[1] == _Z and t0[2] == (Fr(20, 7), 0, 0, 0)
    print('E bipyramid N=7: f = (2/7)/32 = 1/112 exactly; uniform latitude mode: first variation 0, d2 log f/|v|^2 = 2*(20/7)/(2/7)/5 = 4')
    for lab, c in (('cos(2 theta_k)', cosm(2, 0)), ('cos(2 theta_k - 2 pi/5)', cosm(2, -2)), ('sum of both', [_add(a, b) for a, b in zip(cosm(2, 0), cosm(2, -2))])):
        t = second_variation(c); assert t[0] == (Fr(2, 7), 0, 0, 0) and t[1] == _Z and t[2] == _Z
        print(f'E latitude mode {lab}: first and second variation are exactly 0')

if __name__ == '__main__':
    w = [a for a in sys.argv[1:] if a in 'ABCDE'] or ['A', 'B', 'C', 'D', 'E']; T = float(next((a for a in sys.argv[1:] if a not in 'ABCDE'), 50))
    for k in w: {'A': partA, 'B': partB, 'C': lambda: partC(T), 'D': partD, 'E': partE}[k]()
    print('ALL CHECKS PASSED:', *w)
