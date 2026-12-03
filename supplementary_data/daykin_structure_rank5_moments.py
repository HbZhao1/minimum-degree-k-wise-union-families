"""Independent stdlib reconstruction of 86 rank-five mixed moments and PSDs."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import re
import daykin_lit_twocolor_verify as base

DEN5=31*16*20160
p,q,x,y=base.p,base.q,base.x,base.y

def subspaces4(r):
    spaces={}
    for basis in combinations(range(1,16),r):
        points=base.span(basis)
        if len(set(points))==1<<r:
            spaces.setdefault(tuple(sorted(points)),points)
    return list(spaces.values())

def hom6(G,H,points):
    # Direct character sums, independently of the fast Walsh transform.
    size=len(points)
    gx=[sum((1 if (a&i).bit_count()%2==0 else -1)*((G>>z)&1)
            for i,z in enumerate(points)) for a in range(size)]
    hy=[sum((1 if (a&i).bit_count()%2==0 else -1)*((H>>z)&1)
            for i,z in enumerate(points)) for a in range(size)]
    nums=[sum(u**a*v**(6-a) for u,v in zip(gx,hy)) for a in range(7)]
    assert all(value%size==0 for value in nums)
    return [value//size for value in nums]

def prepare(states,oldcounts,decks):
    patterns=base.moments();oldnames=[v[0] for v in patterns]
    gc=[(s&32767).bit_count() for s in states]
    hc=[(s>>15).bit_count() for s in states]
    frequencies=[Counter(deck) for deck in decks]
    gt=[sum(gc[i]*n for i,n in counts.items())//15 for counts in frequencies]
    ht=[sum(hc[i]*n for i,n in counts.items())//15 for counts in frequencies]
    for j,c in enumerate(frequencies):
        assert 15*gt[j]==sum(gc[i]*n for i,n in c.items())
        assert 15*ht[j]==sum(hc[i]*n for i,n in c.items())
    values={name:[16*sum(n*oldcounts[i][k] for i,n in c.items()) for c in frequencies]
            for k,name in enumerate(oldnames)}
    for k,name in enumerate(oldnames):
        match=re.fullmatch(r'(T\d\d)?p(\d+)q(\d+)',name)
        prefix=match.group(1) or '';u,v=map(int,match.group(2,3))
        for newname,sizes,root_sizes in [(f'{prefix}p{u+1}q{v}',gt,gc),(f'{prefix}p{u}q{v+1}',ht,hc)]:
            col=[sum(n*(sizes[j]-root_sizes[i])*oldcounts[i][k] for i,n in c.items())
                 for j,c in enumerate(frequencies)]
            if newname in values:assert values[newname]==col,newname
            else:values[newname]=col
    spaces={r:subspaces4(r) for r in range(1,5)}
    assert [len(spaces[r]) for r in range(1,5)]==[15,35,15,1]
    sums=[]
    for state in states:
        G=(state&32767)<<1;H=(state>>15)<<1;rows=[]
        for r in range(1,5):
            row=[0]*7
            for points in spaces[r]:
                for a,v in enumerate(hom6(G,H,points)):row[a]+=v
            rows.append(row)
        sums.append(rows)
    sixth=[[0]*7 for _ in decks]
    for j,c in enumerate(frequencies):
        for a in range(7):
            raw=gt[j]**a*ht[j]**(6-a)
            raw+=sum(n*(2*gc[i]-gt[j])**a*(2*hc[i]-ht[j])**(6-a) for i,n in c.items())
            assert raw%32==0
            byrank=[sum(n*sums[i][r-1][a] for i,n in c.items()) for r in range(1,5)]
            # Each rank-r subspace lies in 2^(5-r)-1 hyperplanes.
            assert all(v%(2**(5-r)-1)==0 for r,v in enumerate(byrank,1))
            one,two,three,four=[v//(2**(5-r)-1) for r,v in enumerate(byrank,1)]
            value=raw//32-four+2*three-8*two+64*one
            assert 0<=value<=DEN5
            sixth[j][a]=value
    for a in range(7):values[f'T{a}{6-a}p0q0']=[row[a] for row in sixth]
    names=list(values);assert len(names)==86
    return [list(row) for row in zip(*(values[name] for name in names))],names,sixth

def block_definition(info):
    edges=[q-p+a*x+b*y for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]]
    V=[x,y,q*x-p*y,x*x-p*x,x*y-q*x,y*y-q*y]
    W=[x,y,p*x,q*x,p*y,q*y,x*x,x*y,y*y]
    kind=info['kind']
    if kind=='rank5_diamond_linear':return edges[info['edge']],W
    if kind=='rank5_diamond_product':
        a,b=info['edges'];return edges[a]*edges[b],V
    if kind=='rank5_spectral_gram':
        Z=[x**3-p*p*x,x*x*y-p*q*x,x*y*y-q*q*x,y**3-q*q*y]
        Z += [a*z for a in [p,q] for z in [x*x-p*x,x*y-q*x,y*y-q*y,q*x-p*y]]
        return base.Poly(1),W+Z
    if kind=='rank5_indicator_cap':
        caps={'p_plus_x':p+x,'p_minus_x':p-x,'q_plus_y':q+y,'q_minus_y':q-y}
        return caps[info['cap']],W
    if kind=='rank5_zero_edge_product':
        j=info['other_edge'];assert j in [0,2,3]
        return edges[1]*edges[j],W
    raise AssertionError(('Unknown rank-five PSD type',kind))

def coefficient(expr,names,spectral):
    indices={name:i for i,name in enumerate(names)};out=[F(0)]*len(names)
    for (u,v,a,b),value in base.Poly(expr).d.items():
        if spectral:
            assert a+b>=2
            if a+b==2:
                if a:u+=1
                else:v+=1
                name=f'p{u}q{v}'
            elif a+b==3 and a:continue
            else:name=f'T{a}{b}p{u}q{v}'
        else:
            assert a==b==0
            name=f'p{u}q{v}'
        assert name in indices,(name,expr.d)
        out[indices[name]]+=value
    return out

def quadratic_coefficients(info,vector,names):
    weight,basis=block_definition(info);assert len(vector)==len(basis)
    form=sum((a*v for a,v in zip(vector,basis)),base.Poly(0))
    expr=weight*form*form
    full=coefficient(expr,names,True);trivial=coefficient(expr.trivial(),names,False)
    scale=info['coefficient_scale'];assert type(scale) is int and scale>0
    result=[scale*(a-b) for a,b in zip(full,trivial)]
    assert all(v.denominator==1 for v in result)
    return [v.numerator for v in result]

def matrix_coefficients(info,names):
    weight,basis=block_definition(info);result=[]
    scale=info['coefficient_scale'];assert type(scale) is int and scale>0
    for a in basis:
        row=[]
        for b in basis:
            expr=weight*a*b
            full=coefficient(expr,names,True);trivial=coefficient(expr.trivial(),names,False)
            entry=[scale*(v-w) for v,w in zip(full,trivial)]
            assert all(v.denominator==1 for v in entry)
            row.append([v.numerator for v in entry])
        result.append(row)
    return result
