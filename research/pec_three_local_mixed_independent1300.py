"""Independent exact regression of local mixed free-only correction.
Distinguish VTK label changes from new actual geometric intersection, and keep
all unchanged original acceptance criteria. No release claim.
"""
from pathlib import Path as P
import numpy as np,json,math
from collections import Counter
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text();exec(compile(src[:src.index('audits=[]')],'source exact inputs','exec'))
t=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(t[t.index('def add('):t.index('def fixtures(')],'exact contact','exec'))
O=P('test-results/v077-pec-local-mixed-independent1300');O.mkdir(parents=True,exist_ok=True)
D0=folder('mixed1300');f=D0/'localized-diagnostic.npz';assert H(f.read_bytes())=='36ca5347a47a62c876796763c86a955919199d548bcdfde3ab8d85b19f758ee4'
q=np.load(f);a=float(q['a']);X,d=readpose(a);assert np.array_equal(q['offset'],off);Y=q['coordinatesMm'];z={k:Y[off[i]:off[i+1]]for i,k in enumerate(names)}
changes={};rows=[]
for i,k in enumerate(names):
 assert np.array_equal(z[k][raw[k]['pin']],d[k][raw[k]['pin']])
 v=np.flatnonzero((z[k]!=d[k]).any(1));changes[k]={'vertices':v.tolist(),'maxMovementMm':float(norm(z[k]-d[k]).max()),'affectedFaces':np.flatnonzero(np.isin(raw[k]['F'],v).any(1)).tolist()}
 m=mats[k];assert np.array_equal(Y[off[i+3]:off[i+4]][m['I']],z[k][m['major']])
for k,l in spec:
 hb,ub,_=pair(k,l,d[k],d[l],False);ha,ua,_=pair(k,l,z[k],z[l],False);h0,u0,_=baseOld[k,l];tracked=hb|ub|ha|ua|h0|u0
 f,g=raw[k]['F'],raw[l]['F'];affectedA=set(changes[k]['affectedFaces']);affectedB=set(changes[l]['affectedFaces'])
 transitions=[];C=Counter()
 for i,j in sorted(tracked):
  if i not in affectedA and j not in affectedB:continue
  prior,x=classify(d[k][f[i]],d[l][g[j]]);after,y=classify(z[k][f[i]],z[l][g[j]]);orig,o=classify(rest[k][f[i]],rest[l][g[j]])
  flag=lambda h,u:'hit'if (i,j)in h else 'uncertain'if(i,j)in u else 'absent'
  C[prior+'->'+after]+=1
  if prior==after and x==y and flag(hb,ub)==flag(ha,ua):continue
  transitions.append({'faces':[i,j],'source':orig,'before':prior,'after':after,'beforeMeasure':math.sqrt(float(x)),'afterMeasure':math.sqrt(float(y)),'sourceMeasure':math.sqrt(float(o)),'beforeLabel':flag(hb,ub),'afterLabel':flag(ha,ua),'actualNewFromBefore':prior=='separated'and after!='separated','actualNewFromSource':orig=='separated'and after!='separated','sameDimensionIncrease':prior==after and y>x})
 row={'pair':[k,l],'affectedTracked':sum(C.values()),'counts':dict(C),'newLabelHits':sorted(ha-hb),'newLabelUncertain':sorted(ua-ub),'actualNewFromBefore':sum(x['actualNewFromBefore']for x in transitions),'sameDimensionIncrease':sum(x['sameDimensionIncrease']for x in transitions),'transitions':transitions};rows.append(row);print('MIXED_INDEPENDENT',json.dumps(row),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'changes':changes,'rows':rows,'releaseReady':False},indent=2));print('MIXED_CHANGES',json.dumps(changes),flush=True)
