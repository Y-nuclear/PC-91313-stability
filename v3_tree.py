"""Replay v3's actual tree with independently generated nets and exact tests.
Run python -B v3_tree.py from this directory. The two inspected files are read only.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import comb
from pathlib import Path
import sys

import numpy as np
import v3_algebra as algebra

source = Path(__file__).resolve().parent
sys.path.insert(0,str(source))
import verify as target


@lru_cache(16384)
def moments(family,s):
    """Coefficients in mu of integrals against 1, xi, xi^2 by direct integration."""
    rows = []
    r = 1-s
    for j in range(3):
        if family == 'U':
            rows.append((Q(1,j+1)-2*s/(j+2)+s**2/(j+3), Q(0), -Q(1,j+3)))
        else:
            # On the tail take xi=1-r*x.  Expand (1-r*x)^j.
            t1,t2 = (sum(comb(j,i)*(-r)**i/(i+1+p) for i in range(j+1)) for p in (1,2))
            rows.append((s**(j+1)/(j+1)+r*t2, 2*r*r*(t1-t2),
                         -s**(j+3)/(j+3)-s*s*r*t2))
    assert all(type(q) is Q for row in rows for q in row)
    return rows


def minimum(coeff,u,v):
    a,b,c = coeff
    pts = [u,v]
    if c>0 and u < -b/(2*c) < v:
        pts.append(-b/(2*c))
    return min(a+x*(b+x*c) for x in pts)


def exclusion(lo,hi,tag,param):
    l,a,b,c = lo
    L,A,B,C = hi
    u,v = 2*l/3,2*L/3
    if tag == 'center':
        # Sharper joint bound for the third coordinate via the critical point 1.
        vals = [x/3-x**2/6 for x in (l,L)]
        if l<=1<=L:
            vals.append(Q(1,6))
        raw = [(l-1,L-1),(a-L+L**2/3,A-l+l**2/3),
               (b/2+min(vals),B/2+max(vals)),(c+l**2/30,C+L**2/30)]
        return min(t-max(abs(x),abs(y)) for (x,y),t in zip(raw,algebra.RADII))
    mass = max((1+u)/3-A,a-(1-u**2/3))
    if tag == 'mass':
        return mass
    if tag == 'upper':
        if mass>0:
            return mass
        # Eliminate matching s explicitly.  The upper B graph increases
        # in a and decreases in mu, so evaluate at A,u.  Square only if safe.
        disc = 12*A+4*u*u-3
        assert disc >= 1
        rhs = 6*(A-b)-3
        return disc-rhs*rhs if rhs>=0 else -rhs
    num = (Q(param)*2**24)//1
    s = Q(num,2**24)
    assert 0 <= s <= 1
    if tag == 'lower':
        # Tangent intercept from direct integration, no hard-coded intercept.
        m,d,_ = moments('L',s)
        slope = 3*s-1
        vals = [4*y-(2+slope)*x for x,y in zip(m,d)]
        return min(slope*a,slope*A) + minimum(vals,u,v) - B
    assert tag in ('U1','L1','U2','L2')
    lower = tag.startswith('L')
    if not lower:
        s = min(s,1-v)
        assert s>=0 and s+v<=1
    m,d,e = moments(tag[0],s)
    sign = 1 if tag in ('L1','U2') else -1
    verdict = []
    for ell in (s if lower else Q(0), Q(1)):
        k,f = (ell,Q(0)) if tag.endswith('1') else (1+ell,ell)
        # Oriented 6*(c_s - k*d_s + f*a_s), minimized as an exact quadratic.
        ref = [6*sign*(z-k*y+f*x) for x,y,z in zip(m,d,e)]
        actual = sum(max(g*x,g*y) for g,x,y in (
            (sign,c,C), (sign*Q(3,2)*(1-k),b,B), (sign*(2-3*k+6*f),a,A)))
        verdict.append(minimum(ref,u,v)-actual)
    return min(verdict)


def halves(data,axis):
    # Arbitrary precision. Add adjacent values without rounding internally.
    # Floor each edge value only after its final averaging step.
    work = data.swapaxes(0,axis+1)
    n = work.shape[0]-1
    left,right = np.empty_like(work),np.empty_like(work)
    for i in range(n+1):
        left[i] = work[0]//(1<<i)
        right[n-i] = work[-1]//(1<<i)
        if i<n:
            work = work[:-1]+work[1:]
    return left.swapaxes(0,axis+1),right.swapaxes(0,axis+1)


def crosscheck(raw):
    cert = target.cert
    assert algebra.H == cert.projection()
    assert tuple(Q(x)*10**7 for x in cert.COEFFS.split()) == algebra.COEFFS
    assert cert.GAIN == Q(1,100) and cert.SCALE == algebra.SCALE
    assert algebra.RADII == cert.RADII and algebra.BOX == cert.BOX
    for center in (False,True):
        direct = algebra.chart(raw,center)
        supplied = cert.pair(center)
        assert all(dict(x)==dict(y) for x,y in zip(direct,supplied))
        print('Center',center,'matching rational terms',list(map(len,direct)))
    # Last argument below the strict cap for the positive-part chord.
    k,r = 2**21-1,2**19-1
    a = 2**19*k+r
    cube,rest = k**3,r*(3*k*k+3*k+1)
    assert max(cube,rest)<2**63 and a+1 == 8*algebra.SCALE
    threshold = (cube>>17)+(rest>>36)+2
    assert threshold*algebra.SCALE**2 > a**3
    for x,z,expected in [(threshold+1,a,True),(threshold,a,False),(threshold+1,a+1,False)]:
        assert target.positive(np.array([[x],[-z]],dtype=np.int64)) == expected
    print('Chord numerator maxima',cube,rest,'boundary threshold',threshold)


def replay():
    if not __debug__:
        raise RuntimeError('enable assertions')
    for name in ('certificate.py','verify.py'):
        print(name,sha256((source/name).read_bytes()).hexdigest())
    assert Path(target.__file__).resolve() == source/'verify.py'
    assert Path(target.cert.__file__).resolve() == source/'certificate.py'
    raw = algebra.storage()
    crosscheck(raw)
    deg,rows = algebra.exterior(raw)
    root = np.array(rows,dtype=object).reshape((2,)+tuple(n+1 for n in deg))
    assert all(type(x) is int for x in root.flat)
    initial = tuple(zip(*algebra.BOX))
    todo = [(*initial,0,root)]
    leaves,depths = Counter(),Counter()
    gaps = {}
    current = None
    nodes = 0
    original = target.positive,target.propose,target.exclusion
    def finish(tag,depth,gap):
        assert type(gap) in (Q,int)
        assert gap>=0 if tag=='center' else gap>0
        gaps[tag] = min(gap,gaps.get(tag,gap))
        leaves[tag] += 1
        depths[depth] += 1

    def gate(net):
        nonlocal current,nodes
        assert current is None
        lo,hi,depth,expected = todo.pop()
        nodes += 1
        assert net.dtype==np.int64 and np.array_equal(net,expected), ('net',nodes,depth)
        yes = original[0](net)
        if yes:
            x,nz = expected
            # Direct cube in exact integer units, no threshold or chord.
            gap = (x*algebra.SCALE**2-np.maximum(-nz,0)**3).min()
            finish('polynomial',depth,gap)
        else:
            current = (lo,hi,depth,expected)
        return yes

    def proposal(a,b):
        nonlocal current
        lo,hi,d,data = current
        assert tuple(map(Q,a))==lo and tuple(map(Q,b))==hi
        result = original[1](a,b)
        if result is None:
            axis = d%4
            left,right = halves(data,axis)
            mid = (lo[axis]+hi[axis])/2
            assert lo[axis]<mid<hi[axis]
            todo.append((lo[:axis]+(mid,)+lo[axis+1:],hi,d+1,right))
            todo.append((lo,hi[:axis]+(mid,)+hi[axis+1:],d+1,left))
            current = None
        return result

    def remove(a,b,tag,param):
        nonlocal current
        lo,hi,d,_ = current
        assert tuple(map(Q,a))==lo and tuple(map(Q,b))==hi
        independent = exclusion(lo,hi,tag,param)
        value = original[2](a,b,tag,param)
        assert type(value) is Q
        if tag!='upper':
            assert independent >= value
        finish(tag,d,independent)
        current = None
        return value

    target.positive,target.propose,target.exclusion = gate,proposal,remove
    try:
        target.verify_tree()
    finally:
        target.positive,target.propose,target.exclusion = original
    assert current is None and not todo and nodes==2*sum(leaves.values())-1
    assert sum(Q(n,1<<d) for d,n in depths.items())==1
    print('All',nodes,'nets match. Unbounded integer comparisons',nodes*root.size)
    print('Independent leaves',dict(sorted(leaves.items())),'depth',max(depths))
    for tag in sorted(gaps):
        print('Min gap',tag,gaps[tag])
    print('PASS independent tree replay')


if __name__ == '__main__':
    replay()
