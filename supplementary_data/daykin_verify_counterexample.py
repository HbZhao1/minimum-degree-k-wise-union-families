#!/usr/bin/env python3
"""Standard-library-only verification of an arithmetic-flag counterexample exclusion.

Run: python -I -S daykin_verify_counterexample.py CERTIFICATE.json
Every incidence count, spectral polynomial, and rational inequality is rebuilt.
No NumPy, SciPy, floating point, or cached coefficient tables are used.
"""
import itertools as it
import json
import sys
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path

DIMS = [7, 4, 3, 7, 4, 3, 46, 17, 11, 8, 7]
DENOMINATORS = [17360] * 3 + [39060] * 3 + [156240] * 5


def span(basis):
    out = [0]
    for x in basis:
        out += [y ^ x for y in out]
    return out


def mask(points):
    return sum(1 << x for x in points)


def is_cap(points):
    A = set(points)
    return 0 not in A and all(a ^ b not in A for a, b in it.combinations(A, 2))


def xor_all(points):
    out = 0
    for x in points:
        out ^= x
    return out


def invariants(points):
    L = len(points)
    c4 = c5 = c6 = ext1 = ext2 = 0
    for k in (4, 5, 6):
        for C in it.combinations(points, k):
            if xor_all(C):
                continue
            if k == 5:
                c5 += 1
            elif k == 6:
                c6 += 1
            else:
                c4 += 1
                U = set(span(C[:3]))
                outside = [x for x in points if x not in U]
                ext1 += len(outside)
                for x in outside:
                    V = U | {u ^ x for u in U}
                    ext2 += sum(y not in V for y in points)
    assert ext1 == c4 * (L - 4)
    return L, c4, c5, c6, ext1, ext2


def local_J(inv, t, b):
    L, c4, c5, _, ext1, _ = inv
    D = [prod(32 - 2**j for j in range(r)) for r in range(6)]
    I4 = comb(L, 4) - c4 if L >= 4 else 0
    I5 = comb(L, 5) - c4 * (L - 4) - c5 if L >= 5 else 0
    a = [F(1), F(L, D[1]), F(L * (L - 1), D[2]),
         F(L * (L - 1) * (L - 2), D[3]), F(24 * I4, D[4]),
         F(120 * I5, D[5])]
    u4, u5, v4 = F(24 * c4, D[3]), F(120 * c5, D[4]), F(24 * ext1, D[4])
    return (u5 + v4 - (t + 2*b)*u4 - 2*a[5] + (t + 4*b)*a[4]
            - (2*b*t + 2*b*b)*a[3] + b*b*(1+t)*a[2] - b*b*t*a[1])


def rooted_line_types():
    caps = [s for s in range(128)
            if is_cap([x for x in range(1, 8) if s >> (x-1) & 1])]
    maps = [span([1, u, v]) for u in range(2, 8) for v in range(2, 8)
            if len(set(span([1, u, v]))) == 8]
    assert len(caps) == 64 and len(maps) == 24
    canonical = {}
    for s in caps:
        canonical[s] = min(sum(1 << (im[x]-1) for x in range(1, 8)
                               if s >> (x-1) & 1) for im in maps)
    reps = sorted(set(canonical.values()), key=lambda x: (x & 1, x))
    assert len(reps) == 11
    return {s: reps.index(c) for s, c in canonical.items()}


def extension_types(d, roots):
    """Flags extending a fixed d-dimensional root by one dimension."""
    q = 1 << d
    canon = [min(sum(1 << (x ^ z) for x in range(q) if A >> x & 1)
                 for z in range(q)) for A in range(1 << q)]
    lookups = {}
    for root in roots:
        B = [x for x in range(1, q) if root >> (x-1) & 1]
        valid = [A for A in range(1 << q)
                 if all(not (A >> x & 1 and A >> (x ^ b) & 1)
                        for x in range(q) for b in B)]
        reps = sorted({canon[A] for A in valid})
        lookups[root] = {A: reps.index(canon[A]) for A in valid}
    return lookups


def templates():
    r1 = []
    for r in range(1, 32):
        spaces = {}
        for u in range(1, 32):
            if u == r:
                continue
            U = set(span([r, u]))
            for v in range(1, 32):
                if v not in U:
                    pts = span([r, u, v])[1:]
                    spaces.setdefault(mask(pts), pts)
        keys = list(spaces)
        pairs = [(i, j) for i, A in enumerate(keys) for j, B in enumerate(keys)
                 if A & B == 1 << r]
        assert len(spaces) == 35 and len(pairs) == 560
        r1.append((r, list(spaces.values()), pairs))

    planes = {}
    for u in range(1, 32):
        for v in range(u+1, 32):
            pts = [u, v, u ^ v]
            planes.setdefault(mask(pts), pts)
    keys = list(planes)
    r0pairs = [(i, j) for i, A in enumerate(keys) for j, B in enumerate(keys)
               if not A & B]
    assert len(planes) == 155 and len(r0pairs) == 17360

    r2, r3 = [], []
    for a in range(1, 32):
        for b in range(1, 32):
            if a == b:
                continue
            root2 = span([a, b])
            seen, cosets = set(root2), []
            for v in range(1, 32):
                if v not in seen:
                    coset = [v ^ x for x in root2]
                    seen.update(coset)
                    cosets.append(coset)
            assert len(cosets) == 7
            r2.append((root2[1:], cosets))
            for c in range(1, 32):
                if c in root2:
                    continue
                root3 = span([a, b, c])
                seen, cosets = set(root3), []
                for v in range(1, 32):
                    if v not in seen:
                        coset = [v ^ x for x in root3]
                        seen.update(coset)
                        cosets.append(coset)
                assert len(cosets) == 3
                r3.append((root3[1:], cosets))
    assert len(r2) == 930 and len(r3) == 26040
    return r1, (list(planes.values()), r0pairs), r2, r3


def square_counts(B, squares, tables, lookups):
    f = [int(x in B) for x in range(32)]
    byblock = [[] for _ in DIMS]
    for i, s in enumerate(squares):
        assert len(s['v']) == DIMS[s['block']]
        byblock[s['block']].append((i, s['v']))
    result = [0] * len(squares)

    def pattern(points):
        return sum(f[x] << j for j, x in enumerate(points))

    r1, r0, r2, r3 = tables
    lookup1, lookup2, lookup3 = lookups
    for r, spaces, pairs in r1:
        block = f[r]
        if not byblock[block]:
            continue
        labels = [lookup1[pattern(P)] - (7 if block else 0) for P in spaces]
        for i, v in byblock[block]:
            w = [v[j] for j in labels]
            result[i] += sum(w[j] * w[k] for j, k in pairs)

    if byblock[2]:
        spaces, pairs = r0
        labels = [sum(f[x] for x in P) for P in spaces]
        for i, v in byblock[2]:
            w = [v[j] for j in labels]
            result[i] += sum(w[j] * w[k] for j, k in pairs)

    for root, cosets in r2:
        rp = pattern(root)
        if rp not in (0, 1, 3):
            continue
        block = 3 + (0, 1, 3).index(rp)
        if not byblock[block]:
            continue
        labels = [lookup2[rp][pattern(P)] for P in cosets]
        for i, v in byblock[block]:
            w = [v[j] for j in labels]
            result[i] += sum(w)**2 - sum(x*x for x in w)

    for root, cosets in r3:
        rp = pattern(root)
        if rp not in (0, 1, 3, 11, 75):
            continue
        block = 6 + (0, 1, 3, 11, 75).index(rp)
        if not byblock[block]:
            continue
        labels = [lookup3[rp][pattern(P)] for P in cosets]
        for i, v in byblock[block]:
            x, y, z = (v[j] for j in labels)
            result[i] += 2 * (x*y + x*z + y*z)
    return result


def normalized_caps(n):
    base = [1 << i for i in range(n)]
    forbidden = {a ^ b for a, b in it.combinations(base, 2)}
    allowed = [x for x in range(1, 1 << n) if x not in base and x not in forbidden]
    def visit(start, A):
        yield tuple(sorted(A))
        for j in range(start, len(allowed)):
            x = allowed[j]
            if all(a ^ x not in A for a in A):
                yield from visit(j+1, A | {x})
    yield from visit(0, set(base))


def verify_GL_map(source, target, n):
    choices = [x for x in range(1, 1 << n) if target >> x & 1]
    def search(images, basis):
        i = len(basis)
        if i == n:
            return basis
        for y in sorted(choices, key=lambda x: (x != 1 << i, x)):
            if y in images:
                continue
            new = [x ^ y for x in images]
            if any((source >> ((1 << i)+j) & 1) != (target >> z & 1)
                   for j, z in enumerate(new)):
                continue
            answer = search(images+new, basis+[y])
            if answer is not None:
                return answer
        return None
    images = search([0], [])
    assert images is not None, ('missing GL isomorphism', source, target)
    images += [1 << i for i in range(n, 5)]
    transform = span(images)
    assert len(set(transform)) == 32
    assert all((source >> x & 1) == (target >> transform[x] & 1) for x in range(32))


# Build fragment appended to the standard-library combinatorial verifier.

def counter_moments(inv):
    L,c4,c5,c6,e1,e2=inv
    D=[prod(32-2**j for j in range(r)) for r in range(6)]
    I4=comb(L,4)-c4 if L>=4 else 0
    I5=comb(L,5)-c4*(L-4)-c5 if L>=5 else 0
    a=[F(1),F(L,D[1]),F(L*(L-1),D[2]),F(L*(L-1)*(L-2),D[3]),F(24*I4,D[4]),F(120*I5,D[5])]
    m=[F(24*c4,D[3]),F(24*e1,D[4]),F(24*e2,D[5])]
    z=[F(120*c5,D[4]),F(120*c5*(L-5),D[5])]
    return a,m,z,F(720*c6,D[5])


def absolute_spectral_matrix(inv,t):
    a,m,z,T6=counter_moments(inv)
    Q=[[F(0)]*3 for _ in range(3)]
    Q[0][0]=(1+2*t)*a[3]-(2*t+t*t)*a[2]+t*t*a[1]-m[0]
    Q[0][1]=Q[1][0]=(1+2*t)*a[4]-(2*t+t*t)*a[3]+t*t*a[2]-m[1]
    Q[1][1]=(1+2*t)*a[5]-(2*t+t*t)*a[4]+t*t*a[3]-m[2]
    Q[0][2]=Q[2][0]=2*t*a[4]-t*t*a[3]-z[0]
    Q[1][2]=Q[2][1]=2*t*a[5]-t*t*a[4]-z[1]
    Q[2][2]=m[2]-2*t*m[1]+t*t*m[0]+2*t*a[5]-t*t*a[4]-T6
    return Q


def counter_block(kind,inv,t,lower,upper):
    a,_,_,_=counter_moments(inv)
    if kind=='density_lower_square':
        return [[a[i+j+1]-lower*a[i+j] for j in range(3)] for i in range(3)]
    if kind=='density_upper_square':
        return [[upper*a[i+j]-a[i+j+1] for j in range(3)] for i in range(3)]
    if kind=='density_interval_square':
        return [[(lower+upper)*a[i+j+1]-a[i+j+2]-lower*upper*a[i+j]
                 for j in range(2)] for i in range(2)]
    if kind=='density_moment_square':
        return [[a[i+j] for j in range(3)] for i in range(3)]
    if kind=='alpha_density_moment_square':
        return [[a[i+j+1] for j in range(3)] for i in range(3)]
    if kind=='absolute_spectral_square':
        return absolute_spectral_matrix(inv,t)
    if kind=='lower_spectral_square':
        a,m,z,_=counter_moments(inv)
        R=[[F(0)]*3 for _ in range(3)]
        R[0][0]=(1+t)*a[2]-2*a[3]-t*a[1]
        R[0][1]=R[1][0]=(1+t)*a[3]-2*a[4]-t*a[2]
        R[1][1]=(1+t)*a[4]-2*a[5]-t*a[3]
        R[0][2]=R[2][0]=m[0]-2*a[4]+t*a[3]
        R[1][2]=R[2][1]=m[1]-2*a[5]+t*a[4]
        R[2][2]=z[0]+m[1]-t*m[0]-2*a[5]+t*a[4]
        return R
    raise AssertionError(('unsupported mathematical block',kind))


def counter_quadratic(v,M):
    assert len(v)==len(M)
    return sum(v[i]*v[j]*M[i][j] for i in range(len(v)) for j in range(len(v)))


def counter_main():
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python -I -S daykin_verify_counterexample.py CERTIFICATE.json')
    C=json.loads(Path(sys.argv[1]).read_text())
    assert C['format']=='daykin-counterexample-sos-exact-v1'
    t,lower,upper=F(C['t']),F(C['lower']),F(C['upper'])
    assert 0<t<=lower<=upper<1
    squares=C['squares'];mu=[F(*s['coefficient']) for s in squares]
    assert all(x>0 for x in mu)
    assert all(isinstance(s['scale'],int) and s['scale']>0 for s in squares)
    assert all(isinstance(s['matrix_denominator'],int) and s['matrix_denominator']>0 for s in squares)
    reps=C['cap_masks'];assert len(reps)==39 and len(set(reps))==39
    lookups=(rooted_line_types(),extension_types(2,(0,1,3)),extension_types(3,(0,1,3,11,75)))
    tables=templates()
    indices=[i for i,s in enumerate(squares) if s['kind']=='arithmetic_flag_square']
    flag_squares=[]
    for i in indices:
        s=squares[i];k=s['flag_block']
        assert 0<=k<11 and s['matrix_denominator']==DENOMINATORS[k]
        flag_squares.append({'block':k,'v':s['v']})
    print('Rebuilding integer flag counts and rational density/spectral forms...',flush=True)
    byinv={};totals=[]
    for k,bm in enumerate(reps):
        assert isinstance(bm,int) and 0<=bm<2**32 and not(bm&1)
        points=tuple(x for x in range(1,32) if bm>>x&1)
        assert is_cap(points)
        inv=invariants(points);assert inv not in byinv;byinv[inv]=bm
        q=[None]*len(squares)
        for i,x in zip(indices,square_counts(set(points),flag_squares,tables,lookups)):q[i]=x
        for i,s in enumerate(squares):
            if q[i] is not None:continue
            M=counter_block(s['kind'],inv,t,lower,upper)
            value=s['matrix_denominator']*counter_quadratic(s['v'],M)
            assert value.denominator==1
            q[i]=value.numerator
        assert all(x==s['q'][k] for x,s in zip(q,squares)),('incorrect local coefficient',k)
        total=sum(x*F(y,s['scale']) for x,y,s in zip(mu,q,squares))
        assert total==F(*C['local_totals'][k])
        assert total<0,('local total not strictly negative',k)
        totals.append(total)
    print('Verified',len(squares),'positive rational coefficients and 39 strictly negative local totals.',flush=True)
    count=0
    for n in range(6):
        for points in normalized_caps(n):
            inv=invariants(points);assert inv in byinv
            verify_GL_map(mask(points),byinv[inv],n);count+=1
    assert count==2311
    print('All 2311 normalized caps covered by explicit, pointwise-verified GL maps.',flush=True)
    print('VERIFIED: no sum-free family with',lower,'<= alpha <=',upper,
          'and all nonempty |Fourier coefficients| <= alpha -',t,'.',flush=True)
    print('With the monotonicity and density reductions, the Daykin degree bound is',t/2,'* 2^n.',flush=True)


if __name__=='__main__':
    counter_main()
