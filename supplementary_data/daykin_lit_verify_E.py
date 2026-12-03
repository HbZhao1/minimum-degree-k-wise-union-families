#!/usr/bin/env python3
"""Pure-standard-library exact verifier for the six-moment E certificate.

Uses the independently rebuilding flag routines in daykin_verify_certificate.py.
No numerical search data or NumPy files are consulted.
"""
import json
import sys
from fractions import Fraction as F
from math import prod, comb, lcm
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import daykin_verify_certificate as base


def local_E(inv,t,b):
    m,c4,c5,c6,e1,e2=inv
    D=[prod(32-2**j for j in range(r)) for r in range(6)]
    return (F(-720*c6+24*e2,D[5])+(2*b+t)*F(120*c5,D[4])
            -t*F(24*e1,D[4])-(b*b+2*b*t)*F(24*c4,D[3])
            +b*b*F(m*(m-1)*(m-2),D[3])-b*b*t*F(m*(m-1),D[2]))


def density_matrices(inv,lower,upper):
    m,c4,c5,*_=inv
    D=[prod(32-2**j for j in range(r)) for r in range(6)]
    I4=comb(m,4)-c4 if m>=4 else 0
    I5=comb(m,5)-c4*(m-4)-c5 if m>=5 else 0
    a=[F(1),F(m,D[1]),F(m*(m-1),D[2]),F(m*(m-1)*(m-2),D[3]),F(24*I4,D[4]),F(120*I5,D[5])]
    scales=[lcm(lower.denominator,upper.denominator)*D[5]]*2
    scales.append(lcm(lower.denominator,upper.denominator,(lower*upper).denominator)*D[5])
    matrices=[
        [[a[i+j+1]-lower*a[i+j] for j in range(3)] for i in range(3)],
        [[upper*a[i+j]-a[i+j+1] for j in range(3)] for i in range(3)],
        [[-a[i+j+2]+(lower+upper)*a[i+j+1]-lower*upper*a[i+j] for j in range(2)] for i in range(2)]
    ]
    result=[]
    for M,scale in zip(matrices,scales):
        Q=[[x*scale for x in row] for row in M]
        assert all(x.denominator==1 for row in Q for x in row)
        result.append([[int(x) for x in row] for row in Q])
    return result,scales


def main():
    C=json.loads(Path(sys.argv[1]).read_text())
    assert C['kind']=='E'
    t,b=F(C['t']),F(C['b'])
    assert b>0
    reps=C['cap_masks'];assert len(set(reps))==39
    mu=[F(*s['exact_multiplier']) for s in C['squares']]
    assert all(x>0 for x in mu)
    flags=[s for s in C['squares'] if s['block']<11]
    lookup=(base.rooted_line_types(),base.extension_types(2,(0,1,3)),base.extension_types(3,(0,1,3,11,75)))
    tables=base.templates();byinv={};residuals=[]
    for k,bm in enumerate(reps):
        assert 0<=bm<2**32 and bm&1==0
        B=tuple(x for x in range(1,32) if bm>>x&1);assert base.is_cap(B)
        inv=base.invariants(B);assert inv not in byinv;byinv[inv]=bm
        E=local_E(inv,t,b);assert E==F(*C['E'][k])
        flagq=iter(base.square_counts(set(B),flags,tables,lookup))
        localizers=[]
        if 'density_interval' in C:
            lower,upper=map(F,C['density_interval'])
            localizers,scales=density_matrices(inv,lower,upper)
            assert scales==C['density_block_scales']
        q=[]
        for s in C['squares']:
            assert isinstance(s['scale'],int) and s['scale']>0
            if s['block']<11:
                val=next(flagq)
            else:
                M=localizers[s['block']-11];v=s['v'];assert len(v)==len(M)
                val=sum(v[i]*M[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
            assert val==s['q'][k];q.append(val)
        rem=-E-sum(x*F(y,s['scale']) for x,y,s in zip(mu,q,C['squares']))
        assert rem==F(*C['exact_residuals'][k]) and rem>=0
        residuals.append(rem)
    count=0
    for n in range(6):
        for B in base.normalized_caps(n):
            inv=base.invariants(B);assert inv in byinv
            base.verify_GL_map(base.mask(B),byinv[inv],n);count+=1
    assert count==2311
    print('EXACT VERIFIED:',len(mu),'positive rational squares;',sum(x==0 for x in residuals),'zero residuals;',sum(x>0 for x in residuals),'positive residuals; all 2311 caps covered.',flush=True)
    print('E_(t,b)<=0 for t=',t,'b=',b,'density=',C.get('density_interval','unrestricted'),flush=True)


if __name__=='__main__':
    main()
