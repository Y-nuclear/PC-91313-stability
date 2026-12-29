"""Exact construction for the strengthened PC-91313 inequality.
Python 3.11+, NumPy, SymPy. Coordinates follow Zhang #13556.
"""
from math import comb, factorial, prod, lcm
from itertools import product
import sympy as sp
import numpy as np
from sympy.polys.rings import ring

R = sp.Rational
COEFFS = """0.0205706 0.0946270 -0.2048360 0.1317641 -0.3876992 1.4042790
-1.8277461 0.8154976 0.2117584 -0.2312602 -0.5628939 1.6080255
-1.1252323 0.3378880 -1.7403178 3.7767678 -4.0000000
1.7550481 -1.0217520 1.6957152 1.3422292 -2.6592865"""
GAIN = R(1,100)
RADII = tuple(map(R, ['0.06','0.03','0.0225','0.0225']))
BOX = ((0,R(3,2)), (R(1,4),1), (R(-1,2),0), (R(-1,8),R(1,8)))
SCALE = 1<<37

def require(cond, message):
    if not cond:
        raise ArithmeticError(message)

def projection():
    # A simple rational lower bound on the inverse of the Gram matrix.
    H = sp.Matrix([[58274,-64826,91377],[-64826,329477,-249131],
                   [91377,-249131,581884]]) / 10000
    V = sp.Matrix([[R(2,3),0,0],[R(2,3),-1,0],[R(2,3),-3,R(12,5)]])
    # 1/(3-2t) uses a positive geometric tail bounded by (2/3)^48.
    A = sp.Matrix(3,3,lambda i,j:sum(R(2,3)**k/(3*(k+i+j+1)) for k in range(48)))
    B = sp.Matrix(3,3,lambda i,j:R(2,3)**48/(1+i+j))
    for mat in (H, H.inv()-V*(A+B)*V.T):
        require(all(mat[:k,:k].det()>0 for k in (1,2,3)), "Gram bound")
    return H

def pair(center):
    # Build the same polynomials in a center box and in an exterior box.
    algebra, s, t, r, w = ring("s,t,r,w", sp.QQ)
    f = sp.QQ.convert
    if center:
        h, m, i, j = [v*f(d) for v,d in zip((s,t,r,w), RADII)]
        L = 1+h
        a = m+L-L**2/3
        b = 2*i-2*L/3+L**2/3+2*a
        c = (j-L**2/30+3*b/2-a)/6
    else:
        L,a,B,C = [f(lo)+v*f(hi-lo) for v,(lo,hi) in zip((s,t,r,w),BOX)]
        b = B+2*a
        c = (C+3*b/2-a)/6
        h = L-1
    coeff = [f(R(v)) for v in COEFFS.split()]
    H = projection()
    z = (a-(L+1)/3, (b-2*a)/2+f(R(1,6)), 6*c-3*b/2+a+(2*L-1)/30)
    e = coeff[0]*(sum(z[i]*z[j]*f(H[i,j]) for i,j in product(range(3), repeat=2))-h*h/2)
    U = 1+3*L*(a-1)
    V = f(R(3,2))+6*L*((1-L)*(a-1)+L*(b-2)/4)
    Ud = 3*(1-b)
    Vd = 6*((1-L)*(1-b)+L*(a-5*c))
    # Monomials of homogeneous degree d in increasing U exponent.
    def forms(degs, idx):
        value, rate = algebra.zero, algebra.zero
        for d in degs:
            for i in range(d+1):
                j = d-i
                p = coeff[next(idx)]
                value += p*U**i*V**j
                if i:
                    rate += i*p*U**(i-1)*V**j*Ud
                if j:
                    rate += j*p*U**i*V**(j-1)*Vd
        return value, rate
    _, Fd = forms([2,3,4], iter([1,2,3,4,5,6,7,13,14,15,16,17]))
    T, Td = forms([1,2,3], iter([8,9,10,11,12,18,19,20,21]))
    T += f(R(3,4))
    X = 2*a*(b*T-L*a*Td)
    Z = 2*((3-2*L)*a*T+L*((b+1)/2+Fd-4*Td/9-e)+f(GAIN)*h**2)/3
    return X,Z

def transform(net, axis, matrix):
    return np.moveaxis(np.moveaxis(net,axis,-1) @ matrix.T, -1, axis)

def root():
    X,Z = pair(False)
    deg = tuple(int(max(d,e)) for d,e in zip(X.degrees(),Z.degrees()))
    net = np.zeros((2,)+tuple(d+1 for d in deg), dtype=object)
    for row,poly in enumerate((X,-Z)):
        den = lcm(*(int(c.denominator) for c in poly.values()))
        tab = net[row]
        for key,v in poly.items():
            tab[key] = int(v*den)
        for axis,d in enumerate(deg):
            m = np.array([[comb(i,j)*factorial(j)*factorial(d-j)
                           for j in range(d+1)] for i in range(d+1)],dtype=object)
            tab = transform(tab,axis,m)
            den *= factorial(d)
        net[row] = (tab*SCALE)//den
    cap = int(np.abs(net).max())
    require(cap << max(deg) < (1<<62), "int64 split bound")
    print("Exterior degrees",deg,"coefficient bound",cap,flush=True)
    return deg, net.astype(np.int64)

def center():
    X,Z = pair(True)
    zero=(0,)*4
    require(X[zero]==Z[zero]==1 and sum(abs(v) for v in X.values())<2,
            "center positivity for X")
    Q = X-Z**3
    require(min(map(sum,Q))==2, "double zero")
    d = 8
    den = lcm(*(int(c.denominator) for c in Q.values()))
    tab = np.zeros((d-1,)+(d+1,)*4,dtype=object)
    tail = 0
    for key,v in Q.items():
        order = sum(key)
        if order>d:
            tail += abs(int(v*den))
        else:
            tab[(order-2,)+key]=int(v*den)
    mat = np.array([[comb(i,k)*factorial(k)*factorial(d-2-k)
                     for k in range(d-1)] for i in range(d-1)],dtype=object)
    tab = transform(tab,0,mat)
    tab[:,0,0,0,0] -= tail*factorial(d-2)
    basis = np.array([[sum(comb(j,k)*(-1)**(j-k)*2**k*comb(i,k)*
                           factorial(k)*factorial(d-k) for k in range(j+1))
                      for j in range(d+1)] for i in range(d+1)],dtype=object)
    left = np.array([[comb(i,j) << (d-i) for j in range(d+1)]
                     for i in range(d+1)],dtype=object)
    leaves,depthmax = 0,0
    for axis,sign in product(range(4),(-1,1)):
        powers = np.array([sign**j for j in range(d+1)],dtype=object)
        patch = np.moveaxis(tab,axis+1,-1)@powers
        for j in range(1,4):
            patch = transform(patch,j,basis)
        for block in patch:
            stack = [(block,0)]
            while stack:
                a,depth = stack.pop()
                if a.min()>0:
                    leaves+=1
                    depthmax=max(depthmax,depth)
                    continue
                require(depth<28 and a[0,0,0]>0,"center unresolved")
                for sub in (left,left[::-1,::-1]):
                    stack.append((transform(a,depth%3,sub),depth+1))
    print("Center strict after division, leaves",leaves,"depth",depthmax,
          "terms",len(Q),flush=True)

if __name__=="__main__":
    center()
    root()

