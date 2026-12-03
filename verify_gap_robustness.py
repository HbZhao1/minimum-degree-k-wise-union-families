#!/usr/bin/env python3
"""Exact robustness audit of the existing 31-certificate chain.

The old certificates are unchanged. This script bounds the change in every
pointwise certificate when ell=1/8 is replaced by ell=1/8-2**(-N), and the
last q endpoint 13/40 is extended by the same amount. Old pointwise margins
are read from hash-checked certificates whose full original verifiers are
provided separately. Every normalized incidence coordinate lies in [0,1],
so the l1 norm of a coefficient change bounds its value on every state.
No numerical tolerances or optimizers are used.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

ap=ArgumentParser(description=__doc__)
ap.add_argument('--source',required=True)
ap.add_argument('--exponent',type=int,default=40)
ap.add_argument('--output')
args=ap.parse_args()
if not __debug__: raise RuntimeError('Assertions must remain enabled.')
root=Path(args.source).resolve()
sys.path.insert(0,str(root))
import daykin_lit_twocolor_verify as base
import daykin_lit_verify_E as ecoeff

eps=F(1,2**args.exponent)
ell0=F(1,8); ell=ell0-eps
assert 0<eps<F(1,10000)
pre=json.loads((root/'daykin_lit_twocolor_manifest_507_8000.json').read_text())
cover=json.loads((root/'daykin_complete_coverage_manifest.json').read_text())
names={name:i for i,(name,_,_) in enumerate(base.moments())}

def read(entry):
    data=(root/entry['file']).read_bytes()
    assert hashlib.sha256(data).hexdigest()==entry['sha256']
    return json.loads(data)

def dom(lo,up,qi):
    out=[(-lo,F(1),F(0)),(up,F(-1),F(0)),(F(0),F(-1),F(1)),
         (F(-3,10),F(1),F(1)),(F(9,20),F(-1),F(-1))]
    if qi: out +=[(-qi[0],F(0),F(1)),(qi[1],F(0),F(-1))]
    return out

def norm(v): return sum(abs(x) for x in v)
def diff(a,b): return [x-y for x,y in zip(a,b)]

def setup(cert):
    lo,up=F(cert['lower']),F(cert['upper'])
    assert lo==ell0
    qi=list(map(F,cert['q_interval'])) if 'q_interval' in cert else None
    qnew=None if qi is None else [qi[0],qi[1]+(eps if qi[1]==F(13,40) else 0)]
    d0,d1=dom(lo,up,qi),dom(ell,up,qnew)
    cache={}
    def block_bounds(index,vec):
        key=(index,tuple(vec))
        if key in cache:return cache[key]
        info=cert['blocks'][index]; kind=info['kind']
        if kind=='flag':
            # Each entry is a nonnegative incidence count at most its denominator.
            oldbound=info['denominator']*norm(vec)**2; change=F(0)
        elif kind=='flag_density':
            assert len(vec)==1
            source=cert['blocks'][info['source']]
            assert source['kind']=='flag'
            z=info['domain']
            # Conservatively bound the row by its width times the entry bound.
            factor=vec[0]**2*info['scale']*source['denominator']*len(source['reps'])
            oldbound=factor*norm(d0[z]);change=factor*norm(diff(d1[z],d0[z]))
        else:
            c0=base.symbolic_block(info,names,lo,up,qi)
            c1=base.symbolic_block(info,names,ell,up,qnew)
            if kind=='harris_quintic_cap' and info['a']==0 and qi is None:
                # The helper's default q cap is fixed at 13/40.
                c1[0][0][names['p0q4']] += eps
            oldbound=F(0);change=F(0)
            for i,a in enumerate(vec):
                for j,b in enumerate(vec):
                    factor=abs(a*b)*info['denominator']
                    oldbound += factor*norm(c0[i][j])
                    change += factor*norm(diff(c1[i][j],c0[i][j]))
        cache[key]=(oldbound,change)
        return cache[key]
    return d0,d1,block_bounds

report={'epsilon':str(eps),'new_lower':str(ell),'q_upper':str(F(13,40)+eps),'certificates':[]}
def record(label,filename,margin,change):
    assert margin>0 and 0<=change<margin, (label,margin,change)
    report['certificates'].append({'label':label,'file':filename,'old_margin':str(margin),
        'uniform_change_bound':str(change),'remaining_margin':str(margin-change)})
    print(label,'PASS; remaining margin > 0; change / old margin =',float(change/margin),flush=True)

certs=[read(e) for e in pre['certificates']]
assert len(certs)==10
# P01 is unchanged, including its input density interval.
p01=certs[0]
assert F(p01['t'])==F(1289,10000)
assert [F(p01['lower']),F(p01['upper'])]==[F(3,20),F(1,4)]
oldtot=[F(*x) for x in p01['local_totals']]
record('P01',pre['certificates'][0]['file'],-max(oldtot),F(0))
# P02: all square terms are unchanged. Only the explicit E_(t,b) changes.
p02=certs[1]
assert F(p02['t'])==ell0 and list(map(F,p02['density_interval']))==[F(9,40),F(1,4)]
changes=[]
for i,bmask in enumerate(p02['cap_masks']):
    points=[x for x in range(1,32) if bmask>>x&1]
    inv=ecoeff.base.invariants(points)
    old=ecoeff.local_E(inv,ell0,F(p02['b']))
    assert old==F(*p02['E'][i])
    changes.append(abs(ecoeff.local_E(inv,ell,F(p02['b']))-old))
record('P02',pre['certificates'][1]['file'],min(F(*r) for r in p02['exact_residuals']),max(changes))

up=F(1289,10000)
qcursor=F(7,40)
for i,cert in enumerate(certs[2:],start=2):
    d0,d1,bb=setup(cert)
    change=sum(F(*s['multiplier'])*bb(s['block'],s['v'])[1]/s['scale'] for s in cert['squares'])
    totals=[F(*x) for x in cert['local_totals']]
    if cert.get('kind')=='p_bound':
        margin=min(F(cert['bound'])-F((state&32767).bit_count(),15)-total
                   for state,total in zip(cert['states'],totals))
    else:margin=-max(totals)
    record('P%02d'%(i+1),pre['certificates'][i]['file'],margin,change)
    if i<5:
        assert F(cert['upper'])==up
        up=F(cert['bound'])
    else:
        assert F(cert['upper'])==F(637,5000)
        assert F(cert['q_interval'][0])==qcursor
        qcursor=F(cert['q_interval'][1])
        if i>5:assert F(cert['bound'])==F(507,4000)
assert up==F(637,5000) and qcursor==F(13,40)

cursor=F(9,40)
for i,entry in enumerate(cover['intervals'],start=1):
    cert=read(entry)
    assert cert['kind']=='rank5_extendibility_farkas'
    assert F(cert['upper'])==F(507,4000)
    assert F(cert['q_interval'][0])==cursor
    cursor=F(cert['q_interval'][1])
    d0,d1,bb=setup(cert)
    common=cert['coefficient_denominator']
    change=sum(F(s['coefficient_numerator'],common)*bb(s['block'],s['v'])[1]
               for s in cert['squares'])
    for term in cert.get('density_squares',[])+cert.get('localized_squares',[]):
        index=term['domain']; old=list(map(F,term['coefficients']))
        pivot=next(j for j,x in enumerate(d0[index]) if x)
        scale=old[pivot]/d0[index][pivot]
        assert scale>0 and old==[scale*x for x in d0[index]]
        new=[scale*x for x in d1[index]]
        if 'block' in term:
            bk,dk=bb(term['block'],term['v'])
            change += F(term['coefficient_numerator'],common)*496*(norm(diff(new,old))*bk+norm(new)*dk)
        else:
            change += F(term['coefficient_numerator'],common)*496*norm(diff(new,old))
    # rank5_squares depend on formal p,q and no domain endpoint, hence unchanged.
    margin=-F(cert['maximum_deck_numerator'],cert['deck_denominator'])
    assert F(cert['bound'])>=-margin and F(cert['bound'])<0
    record('C%02d'%i,entry['file'],margin,change)
assert cursor==F(13,40)

# The analytic reductions and closed intervals still form a complete chain.
assert ell>F(21,170) # alpha <= 3/20 is excluded by the cubic estimate.
assert (1-ell)*F(7,40)-F(7,40)**2-ell<0
assert F(9,20)-ell==F(13,40)+eps
report['status']='passed'
report['conclusion']='All-pairs branch: p < 1/8 - epsilon; delta < (1 - 8 epsilon) 2^(n-4).'
ratios=[(F(row['uniform_change_bound'])/F(row['old_margin']),row['label'])
        for row in report['certificates']]
maximum_ratio,maximum_label=max(ratios)
report['maximum_change_to_margin_ratio']=str(maximum_ratio)
report['maximum_ratio_certificate']=maximum_label
report['all_changes_below_one_fiftieth_margin']=maximum_ratio<F(1,50)
if args.exponent==40:
    assert report['all_changes_below_one_fiftieth_margin']
if args.output:Path(args.output).write_text(json.dumps(report,indent=2)+'\n')
print('ALL 31 ROBUSTNESS CHECKS PASSED.',flush=True)
print(report['conclusion'],flush=True)
