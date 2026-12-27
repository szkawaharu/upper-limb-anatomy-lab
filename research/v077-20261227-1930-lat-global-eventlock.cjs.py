"""Static conservative event-lock of globally coherent lat transport.
Revert any changed vertices implicated in original-relative shape/contact
violations until the exact diagnostics stop worsening. Existing pins never
move. No clinical or continuous validation."""
from pathlib import Path as P
import json,numpy as np
src=P('recovery1227-1730/work/lat_visible_contact_LP1730.py').read_text()
exec(compile(src[:src.index('def lp(')],'verified source metrics','exec'))
O=P('recovery1227-1930/work');
df=lambda r:np.maximum(.5-r,0)+np.maximum(r-2,0)
def freeze_row(ids,changed,delta,kind):
 if len(ids)==0:return np.zeros(0,dtype=int)
 if kind=='all':return np.unique(ids[changed[ids]])
 # Select the largest moved corner; if all unchanged this row can't arise.
 dd=np.where(changed[ids],delta[ids],-1)
 return np.unique(ids[np.arange(len(ids)),dd.argmax(1)][dd.max(1)>=0])
def eventlock(v,kind):
 q=v.copy();q[fixed]=Q[fixed];history=[]
 for it in range(36):
  changed=(q!=Q).any(1);ids=np.flatnonzero(changed);delta=N(q-Q)
  ar,er=geom(q);badf=np.flatnonzero((df(ar)>df(ar0)+1e-5)|(((ar<.5)|(ar>2))&~badF0));bade=np.flatnonzero((df(er)>df(er0)+1e-5)|(((er<.5)|(er>2))&~badE0))
  stop=[freeze_row(F[badf],changed,delta,kind),freeze_row(E[bade],changed,delta,kind)]
  # First clear shape failures; check moving bone samples once shape is close.
  nb=0;ct=0
  if not(len(badf) or len(bade)) or it%4==0:
   faces=np.flatnonzero(changed[F].any(1));sx=np.r_[ids,n+faces];p=np.r_[q,q[F].mean(1)][sx]
   for name,b in bones.items():
    sr=np.maximum(-query(b,baseSrc[sx]),0);before=depth(name,b,baseNow[sx])-sr;after=depth(name,b,p)-sr
    bad=np.flatnonzero(after>np.maximum(.1,before)+1e-6);nb+=len(bad)
    vi=sx[bad];stop.append(vi[vi<n]);stop.append(freeze_row(F[vi[vi>=n]-n],changed,delta,kind))
   td=target_depth(q);bad=np.flatnonzero(td>np.maximum(.1,td0)+1e-6);ct=len(bad);stop.append(freeze_row(tf[bad],changed,delta,kind))
  lock=np.unique(np.concatenate(stop));lock=lock[changed[lock]]
  history.append(dict(it=it,changed=len(ids),badf=len(badf),bade=len(bade),badBone=nb,targetWorse=ct,locked=len(lock)))
  print(kind,it,len(ids),len(badf),len(bade),nb,ct,len(lock),flush=True)
  if not len(lock):break
  q[lock]=Q[lock]
 return q,history
def stats(q):
 q=(q*s).astype('<f4').astype(float)/s;assert np.array_equal(q[fixed],Q[fixed]);ids=np.flatnonzero((q!=Q).any(1));ar,er=geom(q);td=target_depth(q);r=metrics(q,ids)
 r.update(worseArea=int((df(ar)>df(ar0)+1e-5).sum()),worseEdge=int((df(er)>df(er0)+1e-5).sum()),targetDepthBeforeDeficit=float(np.maximum(td0-.1,0).sum()),targetDepthAfterDeficit=float(np.maximum(td-.1,0).sum()),targetDepthAfterCount=int((td>.1).sum()),targetDepthAfterMax=float(td.max()),targetDepthNew=int(((td>.1)&(td0<=.1)).sum()),targetDepthWorse=int((td>np.maximum(.1,td0)+1e-6).sum()),maxMove=float(N(q-Q).max()),targetChangedVertices=int(((q!=Q).any(1)&np.isin(np.arange(n),seeds)).sum()))
 r['passing']=len(ids)>0 and not any(r[k]for k in ['newArea','newEdge','newBone','worseBone','worseArea','worseEdge','targetDepthNew','targetDepthWorse']) and r['targetDepthAfterDeficit']<r['targetDepthBeforeDeficit']-1e-6 and r['targetDeficitAfter']<=r['targetDeficitBefore']+1e-6
 return r,q
rows=[]
for name in ['1930-lat-inequality-rotation-quarter-150.f32']:
 for kind in ['all','largest']:
  raw=np.fromfile(O/name,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(raw[fixed],Q[fixed]);q,hist=eventlock(raw,kind);r,v=stats(q);r.update(parent=name,parentSHA=H(O/name),kind=kind,history=hist)
  file=O/f'1930-lat-eventlocked-{len(rows)}.f32';(v*s).astype('<f4').tofile(file);r['file']=file.name;r['sha']=H(file);rows.append(r)
  (O/'1930-lat-eventlocked-result.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print('RESULT',name,kind,r['passing'],r['targetDepthAfterDeficit'],r['targetChangedVertices'],r['targetDeficitAfter'],r['changedVertices'],flush=True)
print('COMPLETE',len(rows),flush=True)
