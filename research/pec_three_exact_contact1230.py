"""Exact stored-float triangle contact classification for pectoralis research.
No tolerance relaxation: classify geometric intersection dimension and measure
from rational coordinates, preserve prior gates, and identify new contacts
separately from pre-existing overlap. Not a volume or clinical certificate.
"""
from pathlib import Path as P
from fractions import Fraction as Q
from collections import Counter
import math,json,numpy as np

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(a,t):return tuple(x*t for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def norm2(a):return dot(a,a)
def exact(T):return [tuple(Q.from_float(float(x)) for x in v) for v in T]
def section(A,B,n):
    ds=[dot(sub(p,B[0]),n) for p in A]
    points=[p for p,d in zip(A,ds) if not d]
    for i,j in [(0,1),(1,2),(2,0)]:
        if ds[i]*ds[j]<0:points.append(add(A[i],sc(sub(A[j],A[i]),ds[i]/(ds[i]-ds[j]))))
    return list(dict.fromkeys(points))

def classify(T,U):
    A=exact(T);B=exact(U)
    n=cross(sub(A[1],A[0]),sub(A[2],A[0]))
    m=cross(sub(B[1],B[0]),sub(B[2],B[0]))
    if not any(n) or not any(m):return ('degenerate',Q(0))
    d=cross(n,m)
    if any(d):
        a=section(A,B,m);b=section(B,A,n)
        if not a or not b:return ('separated',Q(0))
        k=max(range(3),key=lambda k:abs(d[k]))
        lo=max(min(p[k] for p in a),min(p[k] for p in b))
        hi=min(max(p[k] for p in a),max(p[k] for p in b))
        if hi<lo:return ('separated',Q(0))
        if hi==lo:return ('point',Q(0))
        return ('segment',(hi-lo)**2*norm2(d)/d[k]**2)
    if dot(sub(A[0],B[0]),m):return ('separated',Q(0))
    # Exact coplanar clipping in 3D by the three oriented edge half-planes.
    poly=A
    for i,j in [(0,1),(1,2),(2,0)]:
        e=sub(B[j],B[i])
        def side(p):return dot(cross(e,sub(p,B[i])),m)
        if not poly:return ('separated',Q(0))
        out=[]
        for p,q in zip(poly,poly[1:]+poly[:1]):
            x=side(p);y=side(q)
            if x>=0:out.append(p)
            if x*y<0:out.append(add(p,sc(sub(q,p),x/(x-y))))
        poly=list(dict.fromkeys(out))
    if not poly:return ('separated',Q(0))
    if len(poly)==1:return ('point',Q(0))
    c=(Q(0),Q(0),Q(0))
    for p,q in zip(poly,poly[1:]+poly[:1]):c=add(c,cross(p,q))
    m2=norm2(c)/4
    if m2:return ('area',m2)
    z=max(norm2(sub(p,q)) for p in poly for q in poly)
    return ('segment',z) if z else ('point',Q(0))

def fixtures():
    T=[[0,0,0],[2,0,0],[0,2,0]]
    cases=[([[3,0,0],[4,0,0],[3,1,0]],'separated',0),
      ([[0,0,1],[2,0,1],[0,2,1]],'separated',0),
      ([[2,0,0],[3,0,0],[2,1,0]],'point',0),
      ([[0,0,0],[2,0,0],[2,-1,0]],'segment',4),
      ([[0,0,0],[2,0,0],[0,2,0]],'area',4),
      ([[.5,0,-1],[.5,0,1],[.5,1,0]],'segment',1),
      ([[0,0,1],[0,0,2],[.5,1,0]],'point',0),
      ([[3,0,-1],[3,0,1],[3,1,0]],'separated',0)]
    for U,k,v in cases:
      for a,b in [(T,U),(U,T),(T[::-1],U[::-1])]:
        assert classify(a,b)==(k,Q(v)),(a,b,classify(a,b),k,v)
    print('EXACT_FIXTURES',len(cases)*3,flush=True)
fixtures()
# Reuse original source and existing strict pair enumerator; do not re-run LP.
r=P('research/pec_three_early_contact2_1200.py').read_text()
exec(compile(r[:r.index('audits=[]')],'prior_exact_inputs','exec'))
O=P('test-results/v077-three-exact-contact1230');O.mkdir(parents=True,exist_ok=True)
out=[]
for a in [.000625,.0025,.02,.12]:
    _,d=readpose(a);rows=[]
    for i,k in enumerate(names):
      for b in names[i:]:
        h0,u0,_=baseOld[k,b];h,u,_=pair(k,b,d[k],d[b],False)
        target=(h-h0)|(u-u0)
        # Also inspect removed labels; these may hide increased intersection.
        changed=target|(h0-h)|(u0-u)
        tracked=changed
        # Inspect every near or overlapping pair at the first checkpoint.
        if a==.000625:tracked=h0|u0|h|u
        counts=Counter();targetCounts=Counter();examples=[];metrics=Counter();byPrior=Counter();worsened=[]
        for j,l in sorted(tracked):
          f=raw[k]['F'][j];g=raw[b]['F'][l]
          p,x=classify(rest[k][f],rest[b][g]);q,y=classify(d[k][f],d[b][g])
          counts[p+'->'+q]+=1
          flag='hit' if (j,l) in h0 else 'uncertain' if (j,l) in u0 else 'absent'
          new='hit' if (j,l) in h else 'uncertain' if (j,l) in u else 'absent'
          if (j,l) in target:
            targetCounts[p+'->'+q]+=1;byPrior[flag+'->'+new]+=1
          if q=='degenerate' or p=='degenerate':metrics['degenerate']+=1
          elif p=='separated' and q!='separated':metrics['genuineNewContacts']+=1;worsened.append((j,l,p,q,0.,math.sqrt(float(y)) ))
          elif q in ('segment','area') and p==q:
            if y>x:
              metrics['largerSameDimension']+=1;metrics['maxIncreaseMicroUnits']=max(metrics['maxIncreaseMicroUnits'],math.ceil((math.sqrt(float(y))-math.sqrt(float(x)))*1e6))
              worsened.append((j,l,p,q,math.sqrt(float(x)),math.sqrt(float(y))))
            elif y<x:metrics['smallerSameDimension']+=1
            else:metrics['equalSameDimension']+=1
          elif p=='point' and q in ('segment','area') or p=='segment' and q=='area':
            metrics['increasedDimension']+=1;worsened.append((j,l,p,q,math.sqrt(float(x)),math.sqrt(float(y))))
          if (j,l) in target:examples.append({'faces':[j,l],'previousLabel':flag,'candidateLabel':new,'exactRest':p,'exactCandidate':q,'restMeasure':math.sqrt(float(x)),'candidateMeasure':math.sqrt(float(y))})
        row={'pair':[k,b],'parameter':a,'priorHits':len(h0),'priorUncertain':len(u0),'candidateHits':len(h),'candidateUncertain':len(u),'tracked':len(tracked),'target':len(target),'classifications':dict(counts),'targetClassifications':dict(targetCounts),'targetLabelTransitions':dict(byPrior),'metrics':dict(metrics),'targetPairs':examples,'worsenedPairs':worsened,'allUnion':a==.000625}
        rows.append(row)
        print('EXACT_PAIR',json.dumps({k:v for k,v in row.items() if k not in ('targetPairs','worsenedPairs')}),flush=True)
    out.append({'a':a,'rows':rows})
    (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'audits':out,'releaseReady':False},indent=2))
