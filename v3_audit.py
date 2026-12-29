"""Independent v3 audit of the strengthened PC-91313 storage and center.
Run python -I -B v3_audit.py next to the local v3 certificate.py, or supply
its path explicitly as the sole argument. Uses SymPy and the certificate's
NumPy dependency. No Zhang code or files are used. Not an exterior tree test.

Notation and proof method follow Zongzheng Zhang, issue 13556.
Set dz=p dx, h=L-1. The retained term is GAIN*L*h^2 in dz because
p L h^2 = h^2/L - d/dx (L^2/2 - 2L + log L) by L_x=1-p L^2.
"""
from fractions import Fraction
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import comb, lcm, prod
from pathlib import Path
import sys

from sympy import Matrix, QQ, Rational, ring


GAIN = QQ(1, 100)
RADII = (QQ(3, 50), QQ(3, 100), QQ(9, 400), QQ(9, 400))
COEF = [QQ(x, 10**7) for x in (
    205706, 946270, -2048360, 1317641, -3876992, 14042790, -18277461,
    8154976, 2117584, -2312602, -5628939, 16080255, -11252323, 3378880,
    -17403178, 37767678, -40000000, 17550481, -10217520, 16957152,
    13422292, -26592865
)]


def require(condition, what):
    if not condition:
        raise ArithmeticError(what)


def projection(cert):
    # Project t*alpha against q with squared norm weighted by 3-2t.
    # Derive each q from 2/t^3 times int_0^t r^2 P(r) dr for the
    # shifted Legendre test P. Bound the true moment matrix using
    # I_0 = atanh(1/2) and 2 I_j = 3 I_(j-1) - 1/j.
    P = Matrix([[1, 0, 0], [1, -2, 0], [1, -6, 6]])
    V = P*Matrix.diag(Rational(2, 3), Rational(1, 2), Rational(2, 5))
    n = 32
    lows = [sum(Rational(1, (2*k+1)*2**(2*k+1)) for k in range(n))]
    widths = [Rational(4, 3*(2*n+1)*2**(2*n+1))]
    for j in range(1, 5):
        lows.append((3*lows[-1]-Rational(1, j))/2)
        widths.append(3*widths[-1]/2)
    # Absolute row sum bounds the spectral norm of the raw moment error.
    M = Matrix(3, 3, lambda i, j: lows[i+j])
    Gplus = V*(M+3*max(widths)*Matrix.eye(3))*V.T
    H = Matrix([[58274, -64826, 91377], [-64826, 329477, -249131],
                [91377, -249131, 581884]])/10000
    for A in (H, H.inv()-Gplus):
        require(all(A[:k, :k].det() > 0 for k in range(1, 4)), "Gram comparison")
    require(H == cert.projection(), "H mismatch")
    print("PASS independent Gram enclosure and 0 < H < G0^(-1)")
    return [[QQ.convert(H[i, j]) for j in range(3)] for i in range(3)]


def potentials(U, V):
    c = COEF
    F = (c[1]*V**2 + c[2]*U*V + c[3]*U**2 + c[4]*V**3
         + c[5]*U*V**2 + c[6]*U**2*V + c[7]*U**3
         + c[13]*V**4 + c[14]*U*V**3 + c[15]*U**2*V**2
         + c[16]*U**3*V + c[17]*U**4)
    T = (QQ(3, 4) + c[8]*V + c[9]*U + c[10]*V**2 + c[11]*U*V + c[12]*U**2
         + c[18]*V**3 + c[19]*U*V**2 + c[20]*U**2*V + c[21]*U**3)
    return F, T


def at(poly, args):
    """Substitute between polynomial rings with explicit exponent tuples."""
    powers = [[x.ring.one] + [x**k for k in range(1, d+1)]
              for x, d in zip(args, poly.degrees(), strict=True)]
    return sum(c*prod(row[k] for row, k in zip(powers, key)) for key, c in poly.items())


def raw_derivative():
    # Start with the unnormalized storage, dropping c_0 B_0 for now.
    # r=1/p and d=1/D^2. Substitute W=Jd only after differentiating.
    R, L, J, K, K2, Y, r, d = ring("L,J,K,K2,Y,r,d", QQ)
    U = 1 + 3*(J-L)
    V = 6*(QQ(1, 4) + (1-L)*(J-L) + K - L**2/2)
    F, T = potentials(U, V)
    store = (L-J)/2 + 3*Y/4 + (Y-QQ(4, 9))*(T-QQ(3, 4)) + F
    W = J*d
    Ydot = J*(3-2*L-r*d) + W*(r-4*K)
    def dt(A):
        dy = (A.diff(L)*(r-L**2) + A.diff(J)*(r-4*K)
              + A.diff(K)*(J*r-5*K2) + A.diff(Y)*Ydot)
        return dy.compose({Y: W*J})
    remainder = -dt(store) - L**2 - GAIN*L*(L-1)**2
    require(not remainder.diff(r) and not remainder.diff(d).diff(d), "raw cancellation")
    X = 2*remainder.diff(d)
    Z0 = -2*(remainder - d*X/2)/3
    require(remainder == d*X/2 - 3*Z0/2, "coefficient extraction")
    result = X, Z0, U, V, dt(U), dt(V)
    require(all(p.degrees()[4:] == (0, 0, 0) for p in result), "eliminate Y, r, d")
    return result


def check_pair(cert, H, raw, center):
    R, x, y, t, u = ring("x,y,t,u", QQ)
    if center:
        h, m, i, j = [v*r for v, r in zip(R.gens, RADII)]
        L, n, o = 1+h, (m+i)/2, (2*m+3*i+j)/6
        a, b4, c = m+L-L**2/3, n+L/3-L**2/12, o+L/6-L**2/30
    else:
        L, a, B, C = 3*x/2, (1+3*y)/4, (t-1)/2, (2*u-1)/8
        b4 = (B+2*a)/4
        c = (C+6*b4-a)/6
        h = L-1
    # Direct shifted Legendre moments of g(Ls)-2Ls+(2L-1)s^2.
    # Raw moments of g use (1-s)^j as weights.
    M = [v - 2*L/((k+1)*(k+2)) + 2*(2*L-1)/((k+1)*(k+2)*(k+3))
         for k, v in enumerate((a, b4, c))]
    z = (M[0], 2*M[1]-M[0], 6*M[2]-6*M[1]+M[0])
    if center:
        require(z == (m-h**2/3, i+h**2/6, j-h**2/30), "shifted coordinates")
    gram = sum(z[r]*z[s]*H[r][s] for r, s in product(range(3), repeat=2))
    # -c0 Bdot >= lower. The strengthened residual is at least
    # D + Xraw/(2D^2) - 3 Zraw/2, Zraw includes (2/3) GAIN L h^2.
    lower = COEF[0]*L**2*(gram - h**2/2)
    J, K, K2 = L*a, L**2*b4, L**3*c
    args = [L, J, K, K2, R.zero, R.zero, R.zero]
    Xraw, Z0, U, V, dU, dV = (at(p, args) for p in raw)
    require(dU == 3*(L**2-4*K) and
            dV == 6*((1-L)*(L**2-4*K)+J*L**2-5*K2), "rates")
    X = Xraw.exquo(L**3)
    Z = (Z0-2*lower/3).exquo(L)
    # Compare coefficient dictionaries to ignore formal generator names.
    for name, poly, target in zip(("X", "Z"), (X, Z), cert.pair(center), strict=True):
        require(dict(poly) == dict(target), ("polynomial mismatch", center, name))
    print("PASS", "center" if center else "exterior", "X and Z identically",
          "terms", len(X), len(Z), "degrees", X.degrees(), Z.degrees())
    return X, Z


@lru_cache(None)
def basis(degree, lower, upper):
    """Rows of univariate Bernstein coefficients, one row per power.

    At index r, the monomial x^k has coefficient equal to the mean
    k-fold product drawn without replacement from r upper endpoints
    and n-r lower endpoints. A single positive integer clears all entries.
    """
    den = lcm(lower.denominator, upper.denominator)
    a, b = int(lower*den), int(upper*den)
    n = degree
    mult = lcm(*(comb(n, k) for k in range(n+1)))
    mat = []
    for k in range(n+1):
        factor = (mult//comb(n, k))*den**(n-k)
        mat.append(tuple(factor*sum(comb(r, t)*comb(n-r, k-t)*a**(k-t)*b**t
                                    for t in range(k+1)) for r in range(n+1)))
    return mat, mult*den**n


def patch_minimum(poly, box, n):
    # Reconstruct each patch from the original polynomial, with fixed
    # tuple positions for the three coordinates. No parent nets involved.
    current, scale = poly, 1
    for axis, (left, right) in enumerate(box):
        mat, common = basis(n, left, right)
        scale *= common
        columns = {}
        for key, value in current.items():
            col = key[:axis] + key[axis+1:]
            sums = columns.setdefault(col, [0]*(n+1))
            for r, weight in enumerate(mat[key[axis]]):
                sums[r] += value*weight
        current = {k[:axis]+(r,)+k[axis:]: value
                   for k, row in columns.items() for r, value in enumerate(row)}
    # Every column is full after conversion. A missing coefficient is zero
    # and cannot be neglected in a strict lower bound.
    require(len(current) == (n+1)**3, "patch coverage")
    return min(current.values()), scale


def prove_center(X, Z, cutoff=8):
    Q = X-Z**3
    deg = [sum(e) for e in Q]
    weighted = max(e[0]+2*sum(e[1:]) for e in Q)
    print("Terms (X, Q)", len(X), len(Q), "Q degrees", min(deg), max(deg),
          "max weighted degree", weighted)
    require(min(deg) == 2 and weighted == 48, "degrees")
    # check_pair already applied RADII. Work on the whole [-1,1]^4.
    xmax = sum(map(abs, X.values()))
    zmax = sum(map(abs, Z.values()))
    bound = 2 - xmax  # constant term = 1
    require(bound > 0 and Z.coeff(1) == X.coeff(1) == 1, "center constants and X")
    print("X lower bound in units of 10^-12", int(bound*10**12))
    print("|Z| upper bound in units of 10^-12", int(zmax*10**12)+1)
    divisor, integral = Q.clear_denoms()
    divisor = int(divisor)
    require(divisor > 0, "cleared denominator")
    tail = sum(abs(int(c)) for e, c in integral.items() if sum(e) > cutoff)
    print("Upper bound for tail in units of 10^-12", -((-tail*10**12)//divisor))
    radial, common = basis(cutoff-2, Fraction(0), Fraction(1))
    depths = {}
    minimum = None
    for face, sign, r in product(range(4), (-1, 1), range(cutoff-1)):
        p = {(0, 0, 0): -tail*common}
        for e, c in integral.items():
            if sum(e) > cutoff:
                continue
            idx = e[:face] + e[face+1:]
            w = radial[sum(e)-2][r]
            p[idx] = p.get(idx, 0) + w*int(c)*sign**e[face]
        stack = [(0, ((Fraction(-1), Fraction(1)),)*3)]
        while stack:
            depth, box = stack.pop()
            lower, mul = patch_minimum(p, box, cutoff)
            if lower > 0:
                depths[depth] = depths.get(depth, 0) + 1
                value = Fraction(lower, mul*common*divisor)
                if minimum is None or value < minimum:
                    minimum = value
                continue
            require(depth < 18, ("unproved patch", face, sign, r, box))
            axis = depth % 3
            a, b = box[axis]
            mid = (a+b)/2
            for interval in ((a, mid), (mid, b)):
                stack.append((depth+1, box[:axis]+(interval,)+box[axis+1:]))
    print("Accepted patches", sum(depths.values()), "by depth", dict(sorted(depths.items())))
    print("Q/rho^2 lower bound in units of 10^-12", minimum*10**12//1)
    require(minimum > 0, "strict radial bound")


def main():
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("certificate.py")
    require(len(sys.argv) <= 2 and path.name == "certificate.py", "expected v3 certificate.py")
    spec = spec_from_file_location("local_v3_certificate", path)
    cert = module_from_spec(spec)
    spec.loader.exec_module(cert)
    require(tuple(map(QQ.convert, cert.RADII)) == RADII and QQ.convert(cert.GAIN) == GAIN,
            "radii or gain")
    require([QQ.convert(Rational(v)) for v in cert.COEFFS.split()] == COEF, "coefficients")
    H = projection(cert)
    raw = raw_derivative()
    print("PASS raw derivative, 1/p cancellation, gain L*(L-1)^2/100")
    check_pair(cert, H, raw, False)
    prove_center(*check_pair(cert, H, raw, True))
    print("PASS independent center positivity. Exterior tree is separate.")


if __name__ == "__main__":
    main()
