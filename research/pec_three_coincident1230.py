"""A common spatial flow must map identical source coordinates identically,
including numerical free/pinned copies of the same position. Check exact
source coincidences across materials; only repair inconsistent numerical
copies within verified integration-error bound. Not a new anatomical pin,
and never remove fixed source points or claim release acceptance."""
from pathlib import Path as P
import numpy as np,json
from collections import Counter,defaultdict
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text();exec(compile(src[:src.index('audits=[]')],'prior exact inputs','exec'))
t=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(t[t.index('def add('):t.index('def fixtures(')],'exact contact','exec'))
O=P('test-results/v077-three-coincident1230');O.mkdir(parents=True,exist_ok=True)
V=np.concatenate([raw[k]['V']for k in names]);pin0=np.concatenate([raw[k]['p0']for k in names]);pin1=np.concatenate([raw[k]['p1']for k in names]);ids=np.repeat(np.arange(3),np.diff(off[:4]));U,ui,counts=np.unique(V,axis=0,return_inverse=True,return_counts=True)
groups=defaultdict(list)
for j in np.flatnonzero(counts[ui]>1):groups[int(ui[j])].append(int(j))
groups={g:np.array(v,int)for g,v in groups.items()if len(np.unique(ids[v]))>1}
print('COINCIDENT_GROUPS',len(groups),sum(len(v)for v in groups.values()),flush=True)
# Only common exact coordinates; no tolerance-based welding. Record diagnostic
# changes at the same numerical stage, not a physical continuation.
rr=json.load(open(EARLY_DIR/'receipt.json'));out=[]
def exact_pairs(d,old):
 rows=[]
 for a,b in spec:
  h0,u0,_=baseOld[a,b];h,u,_=pair(a,b,d[a],d[b],False)
  C=Counter();pointLengths=[];trueTargets=[]
  for i,j in sorted(h0|u0|h|u):
   f=raw[a]['F'][i];g=raw[b]['F'][j];p,x=classify(rest[a][f],rest[b][g]);q,y=classify(d[a][f],d[b][g]);C[p+'->'+q]+=1
   if p=='separated' and q!='separated' or p=='point' and q in ('segment','area'):
    c=len(set(map(tuple,rest[a][f])).intersection(set(map(tuple,rest[b][g]))))
    C['worseningWithExactCoincidentVertex' if c else 'worseningWithoutExactCoincidentVertex']+=1
    trueTargets.append([i,j,p,q,c,float(y)**.5])
  rows.append({'pair':[a,b],'counts':dict(C),'strictNewHits':len(h-h0),'strictNewUncertain':len(u-u0),'targets':trueTargets})
 return rows
for a in [.000625,.0025,.02,.12]:
 X,d=readpose(a);Y=X.copy();P0=Y[:off[3]];changes=[];hist=Counter();largest=0.;bad=[]
 # Stored incremental numerical convergence is evidence, not a rigorous global
 # trajectory bound. Also cap correction at 1e-9mm; all results remain diagnostic.
 bound=min(1e-9, max(1e-13, next(x['incrementMaxConvergenceMm']for x in rr['rows']if x['a']==a)*4))
 for g,z in groups.items():
  hard=pin0[z]|pin1[z];kind='mixed' if hard.any() and not hard.all() else 'fixed' if hard.all() else 'free';hist[kind]+=1
  if hard.any():
   h=z[hard];ref=P0[h[0]]
   if not np.array_equal(P0[h],np.broadcast_to(ref,(len(h),3))):bad.append({'group':g,'reason':'conflicting original fixed coordinates'});continue
  else:ref=P0[z[0]]
  delta=np.linalg.norm(P0[z]-ref,axis=1);largest=max(largest,float(delta.max()))
  if not (delta>0).any():continue
  hist[kind+'Differ']+=1
  if delta.max()>bound:
   bad.append({'group':g,'reason':'difference exceeds conservative diagnostic cap','maxMm':float(delta.max())});continue
  for j in z[~hard]:
   if not np.array_equal(P0[j],ref):changes.append({'index':int(j),'before':P0[j].tolist(),'after':ref.tolist()});P0[j]=ref
 assert np.array_equal(P0[pin0|pin1],X[:off[3]][pin0|pin1])
 for i,k in enumerate(names):
  m=mats[k];Y[off[i+3]:off[i+4]][m['I']]=Y[off[i]:off[i+1]][m['major']]
 posed={k:Y[off[i]:off[i+1]]for i,k in enumerate(names)}
 b=exact_pairs(d,True);c=exact_pairs(posed,False);material=[]
 for i,k in enumerate(names):
  m=mats[k];E=m['E'];W=Y[off[i+3]:off[i+4]];old=X[off[i+3]:off[i+4]];J=np.linalg.det(np.stack([W[E[:,j]]-W[E[:,0]]for j in (1,2,3)],axis=2)@m['inv']);J0=np.linalg.det(np.stack([old[E[:,j]]-old[E[:,0]]for j in (1,2,3)],axis=2)@m['inv']);material.append({'id':k,'nonpositiveBefore':int((J0<=0).sum()),'nonpositiveAfter':int((J<=0).sum()),'newNonpositive':int(((J0>0)&(J<=0)).sum()),'newBandOut':int((((J<.5)|(J>2))&((J0>=.5)&(J0<=2))).sum()),'maxJDelta':float(abs(J-J0).max())})
 row={'a':a,'hist':dict(hist),'maxMismatchMm':largest,'diagnosticCapMm':bound,'blocked':bad,'freeCopiesChanged':len(changes),'before':b,'after':c,'material':material}
 if changes:
  f=O/f'canonical-common-coordinate-a{a:g}.npz';np.savez_compressed(f,coordinatesMm=Y,offset=off,a=a);row['sha256']=H(f.read_bytes())
 out.append(row);print('COINCIDENT_RESULT',json.dumps({**row,'before':[{k:v for k,v in z.items()if k!='targets'}for z in b],'after':[{k:v for k,v in z.items()if k!='targets'}for z in c]}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
