"""Independent exact verification of two-colour arithmetic certificates.

Uses the Python standard library only.  Enumerates every GL(4,2) map and
every admissible pair, reconstructs moment and flag counts, and checks the
positive rational square certificate with arbitrary-precision integers.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from math import prod
import argparse,json

HERE=Path(__file__).resolve().parent


class Poly:
    def __init__(self,value=0):
        if isinstance(value,dict):self.d={k:F(v) for k,v in value.items() if v}
        elif isinstance(value,Poly):self.d=value.d.copy()
        else:self.d={(0,0,0,0):F(value)} if value else {}
    def __add__(self,other):
        out=self.d.copy()
        for k,v in Poly(other).d.items():out[k]=out.get(k,F(0))+v
        return Poly(out)
    __radd__=__add__
    def __neg__(self):return Poly({k:-v for k,v in self.d.items()})
    def __sub__(self,other):return self+-Poly(other)
    def __rsub__(self,other):return Poly(other)+-self
    def __mul__(self,other):
        out={}
        for a,v in self.d.items():
            for b,w in Poly(other).d.items():
                k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,F(0))+v*w
        return Poly(out)
    __rmul__=__mul__
    def __pow__(self,n):
        out=Poly(1)
        for _ in range(n):out=out*self
        return out
    def trivial(self):
        out={}
        for (u,v,a,b),c in self.d.items():
            k=(u+a,v+b,0,0);out[k]=out.get(k,F(0))+c
        return Poly(out)


p,q,x,y=[Poly({tuple(int(i==j) for i in range(4)):1}) for j in range(4)]


def span(basis):
    out=[0]
    for b in basis:out += [v^b for v in out]
    return out


def all_gl():
    result=[]
    for a in range(1,16):
        for b in range(1,16):
            if b==a:continue
            ab=set(span([a,b]))
            for c in range(1,16):
                if c in ab:continue
                abc=set(span([a,b,c]))
                for d in range(1,16):
                    if d not in abc:result.append(span([a,b,c,d]))
    assert len(result)==20160
    return result


def valid_pairs(n):
    width=(1<<n)-1;result=set()
    for H in range(1<<width):
        points=[v for v in range(1,1<<n) if H>>(v-1)&1]
        sums={a^b for a in points for b in points}
        allowed=[v for v in points if v not in sums]
        for mask in range(1<<len(allowed)):
            G=sum(1<<(v-1) for i,v in enumerate(allowed) if mask>>i&1)
            result.add(G|(H<<width))
    return result


def apply(mask,images):
    out=0
    while mask:
        bit=mask&-mask;mask^=bit
        out|=1<<(images[bit.bit_length()]-1)
    return out


def verify_orbits(states,maps):
    admissible=valid_pairs(4);covered={};sizes=[]
    for index,state in enumerate(states):
        assert state in admissible
        G=state&32767;H=state>>15;local=set()
        for im in maps:local.add(apply(G,im)|(apply(H,im)<<15))
        for image in local:
            assert image not in covered,'Orbit representatives overlap'
            covered[image]=index
        sizes.append(len(local))
    assert set(covered)==admissible
    assert len(admissible)==157346 and len(states)==115
    return covered


def moments():
    patterns=[]
    def add(name,gs,hs):
        G=set(gs);H=set(hs)-G
        patterns.append((name,sorted(G),sorted(H)))
    for deg in range(5):
        for u in range(deg+1):add(f'p{u}q{deg-u}',[1<<j for j in range(u)],[1<<j for j in range(u,deg)])
    for deg in (3,4,5):
        circuit=[1<<j for j in range(deg-1)]+[(1<<(deg-1))-1]
        for a in range(deg+1):
            if deg==3 and a:continue
            for dd in range(6-deg):
                for u in range(dd+1):
                    add(f'T{a}{deg-a}p{u}q{dd-u}',
                        circuit[:a]+[1<<j for j in range(deg-1,deg-1+u)],
                        circuit[a:]+[1<<j for j in range(deg-1+u,deg-1+dd)])
    assert len(patterns)==42
    return patterns


def moment_counts(states,maps,patterns):
    counts=[[0]*len(patterns) for _ in states]
    for col,(_,gs,hs) in enumerate(patterns):
        imagecounts=Counter()
        for im in maps:
            gm=sum(1<<(im[v]-1) for v in gs);hm=sum(1<<(im[v]-1) for v in hs)
            imagecounts[gm,hm]+=1
        for row,state in enumerate(states):
            G=state&32767;H=state>>15
            counts[row][col]=sum(number for (gm,hm),number in imagecounts.items() if G&gm==gm and H&hm==hm)
    return counts


def spaces(rootrank):
    result=[];pairs=[]
    if rootrank==0:
        unique={}
        for a in range(1,16):
            for b in range(1,16):
                if a==b:continue
                points=span([a,b])[1:];unique.setdefault(tuple(sorted(points)),points)
        masks=[sum(1<<v for v in pts) for pts in unique.values()]
        result=list(unique.values())
        pairs=[(i,j) for i,a in enumerate(masks) for j,b in enumerate(masks) if not a&b]
    else:
        roots=[(a,) for a in range(1,16)] if rootrank==1 else [(a,b) for a in range(1,16) for b in range(1,16) if a!=b]
        for root in roots:
            seen=set(span(root));offset=len(result)
            for v in range(1,16):
                if v in seen:continue
                pts=span([*root,v]);seen.update(pts);result.append(pts[1:])
            count=len(result)-offset
            pairs.extend((offset+i,offset+j) for i in range(count) for j in range(count) if i!=j)
    return result,pairs


def local_label(state,info):
    rank=info['root_rank'];flag=info['flag_rank'];width=(1<<flag)-1
    G=state&((1<<width)-1);H=state>>width
    if rank==0:
        # All GL(2,2) permutations of the three nonzero points.
        orbit=[]
        for a in range(1,4):
            for b in range(1,4):
                if a!=b:
                    im=span([a,b]);orbit.append(apply(G,im)|(apply(H,im)<<width))
        canonical=min(orbit)
    else:
        rootwidth=(1<<rank)-1;rg=info['root']&((1<<rootwidth)-1);rh=info['root']>>rootwidth
        if G&((1<<rootwidth)-1)!=rg or H&((1<<rootwidth)-1)!=rh:return -1
        orbit=[]
        for t in range(1<<rank):
            im=[v if v<1<<rank else v^t for v in range(1<<flag)]
            orbit.append(apply(G,im)|(apply(H,im)<<width))
        canonical=min(orbit)
    try:return info['reps'].index(canonical)
    except ValueError:raise AssertionError(('Missing local flag type',state,info))


def flag_counts(states,info):
    spc,pairs=spaces(info['root_rank']);width=(1<<info['flag_rank'])-1;n=len(info['reps'])
    assert len(pairs)==info['denominator']
    lookup={state:local_label(state,info) for state in valid_pairs(info['flag_rank'])}
    result=[]
    for state in states:
        G=state&32767;H=state>>15;labels=[]
        for pts in spc:
            gm=sum(((G>>(v-1))&1)<<j for j,v in enumerate(pts))
            hm=sum(((H>>(v-1))&1)<<j for j,v in enumerate(pts))
            labels.append(lookup[gm|(hm<<width)])
        matrix=[[0]*n for _ in range(n)]
        for a,b in pairs:
            i,j=labels[a],labels[b]
            if i>=0 and j>=0:matrix[i][j]+=1
        result.append(matrix)
    return result


def symbolic_block(info,names,lower,upper,q_interval=None):
    domain=[p-lower,upper-p,q-p,p+q-F(3,10),F(9,20)-p-q]
    if q_interval is not None:domain += [q-q_interval[0],q_interval[1]-q]
    edges=[q-p+e*x+h*y for e,h in [(1,1),(1,-1),(-1,1),(-1,-1)]]
    V=[x,y,q*x-p*y,x*x-p*x,x*y-q*x,y*y-q*y]
    W=[x,y,p*x,q*x,p*y,q*y,x*x,x*y,y*y]
    def coeff(expr,spectral=False):
        out=[F(0)]*len(names)
        for (u,v,a,b),value in Poly(expr).d.items():
            if spectral:
                assert a+b>=2
                if a+b==2:
                    if a:u+=1
                    else:v+=1
                    name=f'p{u}q{v}'
                elif a+b==3 and a:continue
                else:name=f'T{a}{b}p{u}q{v}'
            else:
                assert not(a or b)
                name=f'p{u}q{v}'
            assert name in names,name
            out[names[name]]+=value
        return out
    def sub(a,b):return [v-w for v,w in zip(a,b)]
    def density(weight,vector):return [[coeff(weight*a*b) for b in vector] for a in vector]
    def spectral(weight,vector,subtract=True):
        weight=Poly(weight)
        return [[sub(coeff(weight*a*b,True),coeff((weight*a*b).trivial()))
                 if subtract else coeff(weight*a*b,True) for b in vector] for a in vector]
    kind=info['kind']
    if kind=='density_gram':return density(1,[Poly(1),p,q,p*p,p*q,q*q])
    if kind=='density_linear':return density(domain[info['index']],[Poly(1),p,q])
    if kind=='density_product':
        i,j=info['indices'];return density(domain[i]*domain[j],[Poly(1),p,q])
    if kind=='density_cubic_bound':return density(q-p-p*q-q*q,[Poly(1),p,q])
    if kind=='diamond_linear':return spectral(edges[info['index']],V)
    if kind=='diamond_product':
        i,j=info['indices'];return spectral(edges[i]*edges[j],[x,y])
    if kind=='diamond_zero_edge':return spectral(edges[1],W)
    if kind=='spectral_gram':return spectral(1,W)
    if kind=='diamond_triple':return spectral(prod((edges[i] for i in info['indices']),start=Poly(1)),[x,y])
    if kind=='density_times_diamond':return spectral(domain[info['domain']]*edges[info['edge']],[x,y])
    if kind=='support_cauchy':
        excluded=q if info['excluded']=='q' else p;vector=[x*x,x*y] if info['excluded']=='q' else [x*x,x*y,y*y]
        return [[sub(coeff((1-excluded)*a*b,True),coeff((a*b).trivial())) for b in vector] for a in vector]
    if kind=='harris_cubic':return [[sub(coeff(q**3),coeff(y**3,True))]]
    if kind=='harris_quartic':
        a=info['a'];return [[sub(coeff(x**a*y**(4-a),True),coeff(p**a*q**(4-a)))]]
    if kind=='harris_quintic_cap':
        a=info['a'];qcap=F(13,40) if q_interval is None else q_interval[1]
        cap=upper*p**(a-1)*q**(5-a) if a else qcap*q**4
        return [[sub(coeff(cap),coeff(x**a*y**(5-a),True))]]
    if kind=='harris_quintic_quartic':
        a=info['a'];expr=p*x**(a-1)*y**(5-a) if info['removed']=='g' else q*x**a*y**(4-a)
        return [[coeff(expr-x**a*y**(5-a),True)]]
    if kind=='harris_combined_quintic':
        r=F(info['ratio']);cap=r*F(9,20)+(1-r)*(upper if r<=1 else lower)
        if q_interval is not None:cap=min(cap,upper+r*q_interval[1])
        return [[sub(coeff(cap*(p+r*q)**4),coeff((x+r*y)**5,True))]]
    raise AssertionError(('Unknown block kind',kind))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('certificate');args=ap.parse_args()
    cert=json.loads(Path(args.certificate).read_text());states=cert['states'];maps=all_gl()
    verify_orbits(states,maps);print('Verified 115 GL orbits cover all 157346 admissible pairs.',flush=True)
    pats=moments();names={name:i for i,(name,_,_) in enumerate(pats)};C=moment_counts(states,maps,pats)
    lower,upper=F(cert['lower']),F(cert['upper']);raw={}
    q_interval=list(map(F,cert['q_interval'])) if 'q_interval' in cert else None
    def getblock(k):
        if k in raw:return raw[k]
        info=cert['blocks'][k];kind=info['kind']
        if kind=='flag':out=flag_counts(states,info)
        elif kind=='flag_density':
            source=cert['blocks'][info['source']];base=getblock(info['source']);rootrank=source['root_rank'];flagrank=source['flag_rank']
            outside=(1<<flagrank)-(1<<rootrank);width=(1<<flagrank)-1;rootwidth=(1<<rootrank)-1
            bounds=[p-lower,upper-p,q-p,p+q-F(3,10),F(9,20)-p-q]
            if q_interval is not None:bounds += [q-q_interval[0],q_interval[1]-q]
            w=bounds[info['domain']];const=w.d.get((0,0,0,0),F(0));pc=w.d.get((1,0,0,0),F(0));qc=w.d.get((0,1,0,0),F(0))
            vector=[]
            for state in source['reps']:
                G=state&((1<<width)-1);H=state>>width
                val=info['scale']*(const+pc*F((G>>rootwidth).bit_count(),outside)+qc*F((H>>rootwidth).bit_count(),outside))
                assert val.denominator==1;vector.append(int(val))
            out=[[[sum(M[info['row']][i]*v for i,v in enumerate(vector))]] for M in base]
        else:
            coefficients=symbolic_block(info,names,lower,upper,q_interval);scale=F(info['denominator'],20160)
            ints=[[[v*scale for v in entry] for entry in row] for row in coefficients]
            assert all(v.denominator==1 for row in ints for entry in row for v in entry)
            ints=[[[int(v) for v in entry] for entry in row] for row in ints]
            out=[[[sum(c*v for c,v in zip(Cr,entry)) for entry in row] for row in ints] for Cr in C]
        raw[k]=out;return out
    totals=[F(0)]*len(states)
    for square in cert['squares']:
        mult=F(*square['multiplier']);assert mult>0
        vector=square['v'];block=getblock(square['block'])
        values=[sum(a*M[i][j]*b for i,a in enumerate(vector) for j,b in enumerate(vector)) for M in block]
        assert values==square['q']
        assert max(map(abs,values))==square['scale']
        for i,val in enumerate(values):totals[i]+=mult*F(val,square['scale'])
    assert [[v.numerator,v.denominator] for v in totals]==cert['local_totals']
    if cert.get('kind')=='p_bound':
        bound=F(cert['bound']);index=names['p1q0']
        residuals=[bound-F(Cr[index],20160)-v for Cr,v in zip(C,totals)]
        assert min(residuals)>=0
        print('EXACT VERIFIED: p <=',bound,'=',float(bound),'; positive rational squares:',len(cert['squares']),
              '; zero residuals:',sum(v==0 for v in residuals),'; positive residuals:',sum(v>0 for v in residuals),flush=True)
    else:
        assert max(totals)<0
        print('EXACT VERIFIED: strict Farkas contradiction;',len(cert['squares']),'positive rational squares.',flush=True)


if __name__=='__main__':main()
