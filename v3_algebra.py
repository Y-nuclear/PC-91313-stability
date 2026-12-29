"""Independent derivative, center proof and exterior root for PC-91313-v3.
No imports from v3. Run python -I -B v3_algebra.py.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
import sympy as sp
from sympy.polys.rings import ring

R = sp.QQ
H = sp.Matrix([[58274,-64826,91377],[-64826,329477,-249131],
               [91377,-249131,581884]]) / 10000
COEFFS = (205706,946270,-2048360,1317641,-3876992,14042790,-18277461,
          8154976,2117584,-2312602,-5628939,16080255,-11252323,3378880,
          -17403178,37767678,-40000000,17550481,-10217520,16957152,
          13422292,-26592865)
SCALE = 2**37
BOX = ((Q(0), Q(3,2)), (Q(1,4), Q(1)), (Q(-1,2), Q(0)), (Q(-1,8), Q(1,8)))
RADII = Q(3,50), Q(3,100), Q(9,400), Q(9,400)


def gram():
    # Geometric tail after 64 terms <= (2t/3)^64, pointwise.
    t = sp.Symbol('t')
    q = [sp.Rational(2,3), sp.Rational(2,3)-t, sp.Rational(2,3)-3*t+12*t**2/5]
    r = sp.Rational(2,3)
    I = [sum(r**k/(3*(k+p+1)) for k in range(64)) + r**64/(65+p) for p in range(5)]
    def entry(i,j):
        return sum(c*I[k] for (k,),c in sp.Poly(q[i]*q[j],t).terms())
    upper = sp.Matrix(3,3,entry)
    # H-H*upper*H > 0 implies upper < H^{-1}.
    for mat in (H, H-H*upper*H):
        assert all(mat[:k,:k].det() > 0 for k in range(1,4))
    print("Gram projection verified by 64-term bound")


def storage():
    # Formal derivatives in independent L,J,K, then collect the 1/p coefficient.
    _,L,J,K,K2 = ring("L,J,K,K2", R)
    U = 3*(J-L)+1
    V = 6*((1-L)*(J-L)+K-L**2/2)+R(3,2)
    cv = [R(n,10**7) for n in COEFFS]
    F = sum(cv[i]*term for i,term in zip(
        (1,2,3,4,5,6,7,13,14,15,16,17),
        (V**2,U*V,U**2,V**3,U*V**2,U**2*V,U**3,V**4,U*V**3,U**2*V**2,U**3*V,U**4)))
    T = R(3,4)+sum(cv[i]*term for i,term in zip(
        (8,9,10,11,12,18,19,20,21),
        (V,U,V**2,U*V,U**2,V**3,U*V**2,U**2*V,U**3)))
    # S = A + Y*T + c0*B0.  Y = J^2 / D^2.
    A = (L-J)/2-4*(T-R(3,4))/9+F
    def dot(P):
        dl,dj,dk = [P.diff(v) for v in (L,J,K)]
        assert not (dl+dj+J*dk)
        return -L**2*dl-4*K*dj-5*K2*dk
    # D - Sdot - L^2 - .01 L h^2 >= D + P/D^2 - M + e L^2
    P = 4*K*J*T-J**2*dot(T)
    M = dot(A)+(3-2*L)*J*T+L**2+L*(L-1)**2/100
    return P,M


def chart(raw, center):
    _,x,y,z,w = ring('x,y,z,w',R)
    if center:
        h,m,i,j = [v*R.convert(d) for d,v in zip(RADII,(x,y,z,w))]
        L = 1+h
        a = m+L-L**2/3
        B = 2*i-2*L/3+L**2/3
        C = j-L**2/30
    else:
        L,a,B,C = [v*R.convert(b-c)+R.convert(c) for (c,b),v in zip(BOX,(x,y,z,w))]
        h = L-1
        m,i,j = a-L+L**2/3, B/2+L/3-L**2/6,C+L**2/30
    b = 2*a+B
    J,K,K2 = a*L, b*L**2/4, (C+3*b/2-a)*L**3/6
    vec = m-h*h/3, i+h*h/6, j-h*h/30
    e = R(COEFFS[0],10**7)*(sum(
        R.convert(H[k,l])*vec[k]*vec[l] for k,l in product(range(3),repeat=2))-h**2/2)
    powers = [[val**n for n in range(max(int(poly.degrees()[i]) for poly in raw)+1)]
              for i,val in enumerate((L,J,K,K2))]
    def change(poly):
        return sum(c*powers[0][i]*powers[1][j]*powers[2][k]*powers[3][l]
                   for (i,j,k,l),c in poly.items())
    P,M = map(change,raw)
    return (2*P).exquo(L**3), (2*(M-L**2*e)).exquo(3*L)


def integer(poly):
    den = lcm(*(int(c.denominator) for c in poly.values()))
    a = {key:int(v*den) for key,v in poly.items()}
    assert all(a[key] == v*den for key,v in poly.items())
    return a,den


def net(a,degrees,den,signed=False):
    # Homogenization of each monomial on [0,1] or [-1,1].
    # x=(X+base)/(1+X).  Expand (X+base)^k(1+X)^(d-k).
    data = [a.get(idx,0) for idx in product(*(range(d+1) for d in degrees))]
    base = -1 if signed else 0
    for d in degrees:
        scale = lcm(*(comb(d,i) for i in range(d+1)))
        den *= scale
        def coeff(i,k):
            return (scale//comb(d,i))*sum(
                comb(k,j)*base**(k-j)*comb(d-k,i-j) for j in range(min(i,k)+1))
        matrix = [[coeff(i,k) for k in range(d+1)] for i in range(d+1)]
        stride = len(data)//(d+1)
        out = []
        for offset in range(stride):
            line = data[offset::stride]
            out.extend(sum(u*v for u,v in zip(row,line)) for row in matrix)
        data = out
    return data,den


def exterior(raw):
    X,Z = chart(raw,False)
    deg = tuple(int(max(dx,dz)) for dx,dz in zip(X.degrees(),Z.degrees()))
    assert deg == (8,5,4,2)
    result = []
    for p in (X,-Z):
        a,den = integer(p)
        data,den = net(a,deg,den)
        row = [SCALE*c//den for c in data]
        assert all(b*den <= c*SCALE < (b+1)*den for b,c in zip(row,data))
        result.append(row)
    cap = max(abs(b) for row in result for b in row)
    assert cap*2**max(deg) < 2**63
    print("Root",deg,"entries",sum(map(len,result)),"cap",cap,"split cap",cap*2**max(deg))
    return deg,result


def center(raw):
    X,Z = chart(raw,True)
    origin = 0,0,0,0
    assert X[origin] == Z[origin] == 1
    x_lower = 2-sum(abs(v) for v in X.values())
    assert x_lower > 0
    p,den = integer(X-Z**3)
    assert min(map(sum,p)) == 2
    tail = sum(abs(c) for key,c in p.items() if sum(key)>8)
    keep = [(key,sum(key)-2,c) for key,c in p.items() if sum(key)<=8]
    scale = lcm(*(comb(6,k) for k in range(7)))
    count,deepest,minimum = 0,0,None
    for axis,sign,i in product(range(4),(-1,1),range(7)):
        # Degree-6 Bernstein coefficient in the radius of (X-Z^3)/rho^2.
        a = {(0,0,0):-tail*scale}
        for key,k,c in keep:
            shape = key[:axis]+key[axis+1:]
            a[shape] = a.get(shape,0)+sign**key[axis]*c*comb(i,k)*(scale//comb(6,k))
        row,unit = net(a,(8,8,8),den*scale,signed=True)
        stack = [(row,unit,0)]
        coverage = Q(0)
        while stack:
            data,u,d = stack.pop()
            if min(data)>0:
                count += 1
                coverage += Q(1,2**d)
                deepest = max(d,deepest)
                lo = Q(min(data),u)
                minimum = lo if minimum is None else min(minimum,lo)
                continue
            assert d<20
            left,right = [],[]
            for offset in range(81):
                line,rev = data[offset::81],[]
                for shift in range(8,-1,-1):
                    left.append(line[0]<<shift)
                    rev.append(line[-1]<<shift)
                    line = [x+y for x,y in zip(line,line[1:])]
                right.extend(reversed(rev))
            stack.extend([(left,u<<8,d+1),(right,u<<8,d+1)])
        assert coverage == 1
    print('Center terms',len(p),'leaves',count,'max depth',deepest,
          'X lower >=',int(x_lower*10**12),'/10^12',
          'radial lower >=',minimum*10**15//1,'/10^15')
    assert count == 648 and deepest == 8


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    gram()
    raw = storage()
    exterior(raw)
    center(raw)
