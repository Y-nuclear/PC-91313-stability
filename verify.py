"""Quantitative PC-91313 certificate. Run python -B verify.py.
Geometric inequalities and proof strategy based on Zhang, issue 13556.
This is a separate implementation with higher degree and a positive gap term.
"""
import math
from fractions import Fraction as Q
from collections import Counter
from itertools import product
import numpy as np
import sympy as sp
import certificate as cert
from certificate import require as check

R = sp.Rational

def envelope(s, t, family):
    """Mass, 1st and 2nd moments, collected by powers of t = mu."""
    if family == "U":
        one = s**0  # Preserve the input type, including exact fractions.
        return tuple(one/(j+1) - 2*s/(j+2) + (s*s-t*t)/(j+3)
                     for j in range(3))
    linear, square = (1-s)**2*t, (s*t)**2
    return ((1+2*s+linear-square)/3,
            (1+2*s+3*s*s+2*(1+s)*linear-(1+2*s)*square)/12,
            (1+2*s+3*s*s+4*s**3+(3+4*s+3*s*s)*linear-(1+2*s+3*s*s)*square)/30)


def check_envelopes():
    x, s, t, a, B, C, k, f = sp.symbols("x s t a B C k f")
    r = 1-s
    M = 1-(t*s)**2
    for family in ("U", "L"):
        values = envelope(s, t, family)
        for j, v in enumerate(values):
            if family == "U":
                integrand = x**j*((1-s*x)**2-(t*x)**2)
                exact = sp.integrate(integrand, (x, 0, 1))
            else:
                # Tail substitution xi = 1 - (1-s)*x also covers s = 1.
                tail = r*(1-r*x)**j*(2*t*r*x+(M-2*t*r)*x**2)
                exact = (sp.integrate(x**j*(1-(t*x)**2), (x, 0, s))
                         + sp.integrate(tail, (x, 0, 1)))
            check(sp.expand(v-exact) == 0 and sp.degree(v, t) <= 2, "envelope integration")
        mass, first, _ = values
        graph = 4*first-2*mass
        if family == "U":
            check(sp.expand(graph-mass+1-s/3) == 0, "upper graph")
            check(sp.expand(3*mass-3+t*t+3*s-s*s) == 0, "upper parameter")
        else:
            tangent = (3*s-1)*mass-s-s*s+t*r**3/3+t*t*s**3/3
            check(sp.expand(graph-tangent) == 0, "tangent contact")
            check(sp.expand(graph.diff(s)-(3*s-1)*mass.diff(s)) == 0, "tangent slope")
            check(sp.expand(mass.diff(s)-2*(1-t)*(1+t*s)/3) == 0, "mass derivative")
            # Check the explicit lower formulas used in the JS verifier, too.
            written = ((1+t+(1-t)*(2*s+t*s*s))/3,
                       (6*s*s-3*t*t*s**4+4*s*(M*r+t*r*r)+M*r*r+2*t*r**3)/12,
                       s**3/3-t*t*s**5/5+2*t*(r*r/2-2*r**3/3+r**4/4)
                       +(M-2*t*r)*r*(R(1, 3)-r/2+r*r/5))
            check(all(sp.expand(v-w) == 0 for v, w in zip(values, written)), "written lower")
    b = B+2*a
    c = (C+3*b/2-a)/6
    check(sp.expand(6*(c-k*b/4+f*a)-C-R(3, 2)*(1-k)*B-(2-3*k+6*f)*a) == 0,
          "second-moment comparison form")
    print("Both envelopes integrated. Tangency, upper graph and linear form agree.")


def transfer_intervals(lo, hi):
    l, a, b, c = lo
    L, A, B, C = hi
    return ((l-1, L-1), (a-L+L**2/3, A-l+l**2/3),
            (b/2+l/3-L**2/6, B/2+L/3-l**2/6),
            (c+l**2/30, C+L**2/30))


RADII = tuple(map(Q, cert.RADII))
DYADIC = 1 << 24


def propose(lo, hi):
    """Tentative tags for comparability with Section 5. No acceptance here."""
    l, a, b, c = lo
    L, A, B, C = hi
    u, v = 2*l/3, 2*L/3
    eps = 1e-9
    if 3*A < 1+u-eps or 3*a > 3-u*u+eps:
        return "mass", 0
    delta = 3*(b-A+1)
    if delta > 1+eps or (delta > 0 and 3*A-3+u*u+delta*(3-delta) > eps):
        return "upper", 0
    for n in range(33):
        s = n/32
        if (3*s-1)*(A if s < 1/3 else a)-s-s*s+(u*(1-s)**3+u*u*s**3)/3 > B+eps:
            return "lower", s
    if L-l < 1/4:
        t = (u+v)/2
        m = 1.5*(a+A)
        h = (m-1-t)/(1-t)
        left = min(1., max(0., h/(1+math.sqrt(max(0., 1+t*h)))))
        right = min(1-v, max(0., 1.5-math.sqrt(max(0., m+t*t-.75))))
        pad = eps+20*(v-u)**2
        for family, s, start in (("L", left, left), ("U", right, 0.)):
            ends = [envelope(s, z, family) for z in (u, v)]
            for j in (1, 2):
                tag = family + str(j)
                for ell in (start, 1.):
                    k, f = (ell, 0.) if j == 1 else (1+ell, ell)
                    w, y = 2-3*k+6*f, 1.5*(1-k)
                    ref = [6*(M2-k*M1+f*M0) for M0, M1, M2 in ends]
                    if tag in ("L1", "U2"):
                        if C+max(w*a, w*A)+max(y*b, y*B) >= min(ref)-pad:
                            break
                    elif c+min(w*a, w*A)+min(y*b, y*B) <= max(ref)+pad:
                        break
                else:
                    return tag, s
    if all(max(-p, q) <= float(r)-1e-7 for (p, q), r in zip(transfer_intervals(lo, hi), RADII)):
        return "center", 0
    return None


def second_gap(lo, hi, tag, s, u, v):
    """Exact strict contradiction, enumerating raw moment corners."""
    lower = tag[0] == "L"
    if not lower:
        s = min(s, 1-v)
    check(0 <= s <= (1 if lower else 1-v), "comparison parameter")
    env = [envelope(s, w, tag[0]) for w in (u, (u+v)/2, v)]
    # Desired sign of delta, with delta = actual minus reference.
    # Lower gives >= in (13a), <= in (13b). Upper reverses both.
    direction = (1 if lower else -1) * (1 if tag[1] == "1" else -1)
    margins = []
    for ell in (s if lower else Q(0), Q(1)):
        # Polynomial weights xi*(xi-ell) and (xi-1)*(xi-ell).
        def weight(a, d, c):
            value = c-ell*d
            if tag[1] == "2":
                value += ell*a-d
            return direction*6*value

        actual = []
        for a, B, C in product(*zip(lo[1:], hi[1:])):
            d = (B+2*a)/4
            actual.append(weight(a, d, (C+6*d-a)/6))
        p, mid, q = [weight(*m) for m in env]
        check(all(isinstance(x, Q) for x in (p, mid, q, *actual)), "inexact moments")
        margins.append(min(p, 2*mid-(p+q)/2, q)-max(actual))
    return min(margins)


def exclusion(lo, hi, tag, param):
    """Return a rational proof margin, expressed in each test's natural units."""
    lo, hi = tuple(map(Q, lo)), tuple(map(Q, hi))
    l, a, B, _ = lo
    L, A, topB, _ = hi
    u, v = 2*l/3, 2*L/3
    if tag == "center":
        return min(radius-max(-p, q)
                   for (p, q), radius in zip(transfer_intervals(lo, hi), RADII))
    if tag == "mass":
        return max((1+u)/3-A, a-(1-u*u/3))
    if tag == "upper":
        d = 3*(B-A+1)
        return d-1 if d > 1 else min(d, 3*A-3+u*u+d*(3-d))
    s = Q(math.floor(DYADIC*param), DYADIC)
    check(0 <= s <= 1, "shape parameter")
    if tag == "lower":
        return (min((3*s-1)*x for x in (a, A)) - s - s**2 +
                (u*(1-s)**3+u**2*s**3)/3 - topB)
    check(tag in ("L1", "L2", "U1", "U2"), "unknown test")
    return second_gap(lo, hi, tag, s, u, v)



def transforms(d):
    # Nonnegative matrices with row sums 2**d. Both nets bound from below.
    m = np.array([[math.comb(i,k) << (d-i) for k in range(d+1)]
                  for i in range(d+1)],dtype=np.int64)
    return np.vstack([m,m[::-1,::-1]]).T.copy()


def positive(net):
    # Certify X > max(Z,0)^3 via a chord bound on the scaled positive cube.
    x, nz = net
    if x.min() <= 0 or nz.min() <= -(8 << 37):
        return False
    a = np.maximum(-nz,0)
    # For a = 2^19 k + r the cubic needed in units 2^-37 is
    # at most k^3/2^17 + r*(3k^2+3k+1)/2^36.
    k = a >> 19
    r = a - (k << 19)
    # k < 2^21, r < 2^19. Both products are less than 2^63.
    ceiling = ((k*k*k) >> 17) + ((r*(3*k*k+3*k+1)) >> 36) + 2
    return bool((x > ceiling).all())


def verify_tree():
    check(cert.SCALE==2**37, "cube scaling")
    degrees, root = cert.root()
    maps = list(map(transforms, degrees))
    lower, upper = [tuple(map(float, q)) for q in zip(*cert.BOX)]
    stack = [(lower,upper,root,0)]
    counts, levels = Counter(), Counter()
    nodes = 0
    while stack:
        lo,hi,net,depth = stack.pop()
        nodes += 1
        check(nodes <= 4000000, "limit")
        tag = "polynomial"
        if not positive(net):
            suggestion = propose(lo,hi)
            if suggestion:
                tag, s = suggestion
                gap = exclusion(lo,hi,tag,s)
                check(gap>=0 if tag=="center" else gap>0, ("test",lo,hi,tag,s,gap))
            else:
                check(depth<80, ("unresolved",lo,hi))
                j = depth%4
                mid = (lo[j]+hi[j])/2
                check(lo[j]<mid<hi[j] and hi[j]-mid==mid-lo[j], "midpoint")
                rows = np.moveaxis(net,j+1,-1)
                new = (rows @ maps[j]) >> degrees[j]
                left, right = [np.moveaxis(t,-1,j+1) for t in np.split(new,2,axis=-1)]
                stack.append((lo[:j]+(mid,)+lo[j+1:],hi,right,depth+1))
                stack.append((lo,hi[:j]+(mid,)+hi[j+1:],left,depth+1))
                continue
        counts[tag]+=1
        levels[depth]+=1
    check(nodes==2*sum(counts.values())-1, "tree size")
    check(sum(Q(k,2**d) for d,k in levels.items())==1, "total volume")
    print("Exterior nodes",nodes,"depth",max(levels))
    print("Leaves",dict(sorted(counts.items())))
    print("Verified total volume fraction 1")


if __name__=="__main__":
    check_envelopes()
    cert.center()
    verify_tree()
    print("PASS. Stability coefficient",cert.GAIN)

