"""Research-only legacy mask feasibility experiment. Radial falloff zero
does NOT establish anatomical attachment. Compare allowing three saturated
target points or tiny source-radial neighborhood to move, while all other old
fixed points stay exact. NEVER an accepted attachment revision."""
from pathlib import Path as P
import numpy as np,json
src=P('recovery1227-1730/work/lat_visible_contact_LP1730.py').read_text();exec(compile(src[:src.index('rows=[];best=None')],'existing conservative local constraints','exec'))
O=P('recovery1227-2000/work');legacy=fixed.copy();prov=np.fromfile(O/'lat-prov.provenance.u8','u1');dr=np.fromfile(O/'lat-prov.origin-sample-distance.f64','<f8');assert (prov[legacy]==1).all()
tri=np.array([2177,20611,20629]);assert np.all(legacy[tri])and np.isinf(dr[tri]).all()
corr=np.flatnonzero(legacy&(prov==1)&np.isinf(dr)&(dist<4));assert set(tri)<=set(corr)
print('three',tri.tolist(),'corridor',len(corr),corr.tolist(),flush=True)
rows=[];best=None
for label,released in [('three-target-falloff',tri),('four-mm-source-falloff',corr)]:
 allow=np.zeros(n,bool);allow[released]=True;ids=np.flatnonzero((dist<12)&(~legacy|allow));q=Q.copy()
 for it in range(10):
  sol=lp(q,ids,.12 if it<6 else .05)
  if sol is None or not sol.success: print('LP no solution',label,it,None if sol is None else sol.message,flush=True);break
  q[ids]+=sol.x[:3*len(ids)].reshape(-1,3);q[ids]=(q[ids]*s).astype('<f4').astype(float)/s;assert np.array_equal(q[legacy&~allow],Q[legacy&~allow])
  changed=np.flatnonzero((q!=Q).any(1));ar,er=geom(q);m=metrics(q,changed);td=target_depth(q);df=lambda v:np.maximum(.5-v,0)+np.maximum(v-2,0)
  moved=released[(q[released]!=Q[released]).any(1)];m.update(label=label,it=it,releasedLegacyVertices=released.tolist(),movedLegacyVertices=moved.tolist(),legacyPinMaxMove=float(N(q[released]-Q[released]).max(initial=0)),worseArea=int((df(ar)>df(ar0)+1e-5).sum()),worseEdge=int((df(er)>df(er0)+1e-5).sum()),targetDepthBeforeDeficit=float(np.maximum(td0-.1,0).sum()),targetDepthAfterDeficit=float(np.maximum(td-.1,0).sum()),targetDepthAfterCount=int((td>.1).sum()),targetDepthAfterMax=float(td.max()),targetDepthNew=int(((td>.1)&(td0<=.1)).sum()),targetDepthWorse=int((td>np.maximum(.1,td0)+1e-6).sum()),maxMove=float(N(q-Q).max()))
  m['passesRelativeShapeContactResearchOnly']=not any(m[k]for k in ['newArea','newEdge','newBone','worseBone','worseArea','worseEdge','targetDepthNew','targetDepthWorse'])and m['targetDeficitAfter']<=m['targetDeficitBefore']+1e-6 and m['targetDepthAfterDeficit']<m['targetDepthBeforeDeficit']-1e-5
  m['originalPinGatePassed']=len(moved)==0;file=O/f'2000-legacy-release-{label}-{it}.f32';(q*s).astype('<f4').tofile(file);m['file']=file.name;m['sha']=H(file);rows.append(m)
  print(label,it,'moved',len(moved),'depth',round(m['targetDepthAfterDeficit'],3),'shape',m['newArea'],m['newEdge'],m['worseArea'],m['worseEdge'],'bone',m['newBone'],m['worseBone'],'targetWorse',m['targetDepthWorse'],'research',m['passesRelativeShapeContactResearchOnly'],flush=True)
  if m['passesRelativeShapeContactResearchOnly'] and(best is None or m['targetDepthAfterDeficit']<best['targetDepthAfterDeficit']):best=m
  (O/'2000-lat-legacy-release-feasibility-result.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,best=best,releaseReady=False),indent=2))
print('COMPLETE',len(rows),best is not None,flush=True)
