"""Source-exact witnesses for newly visible bone in observed high135
comparison, only if prior CPU front layer is posterior deltoid and
candidate CPU layer is a shoulder bone. Coarse parent face mapped back
to a genuine source triangle with permuted barycentric weights. Guides
are not anatomical coverage requirements and may not justify penetration."""
from pathlib import Path
s=Path('research/20261231-1930/projection-compare1930.py').read_text().split('rows=[];views=')[0].replace('../deltpost135-actual-verified1900','../screen-actual-verified1930').replace('../deltpost135-payload-verified1900','../screen-payload-verified1930').replace("cand={'screw':payload('v60DeltPost','screw'),'stockfit':payload('v60DeltPost','stockfit')}","cand={'guard':payload('v60DeltPost','guard'),'screen':payload('v60DeltPost','screen')}")
exec(compile(s,'projection-setup','exec'))
tag='v60DeltPost';P0=Path('../grid1500/deltoid-raw');Xraw=np.fromfile(P0/f'{tag}-rest64.bin','<f8').reshape(-1,3);Fraw=np.fromfile(P0/f'{tag}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P0/f'{tag}-parent.bin','<u4');faceP=np.fromfile(P0/f'{tag}-faceP.bin','<i4')
ref=next(x for x in sr['source']if x['id']==tag);Xcoarse=rd(R/'reference',ref['files']['rest'],'<f4');Fcoarse=rd(R/'reference',ref['files']['faces'],'<u4')
from collections import defaultdict
groups=defaultdict(list)
for i,j in enumerate(faceP):
 if j>=0:groups[int(j)].append(i)
rows=[];witnesses=[]
views=[(45,6,(270,70,570,340)),(0,9,(250,55,550,340))]
for yaw,ix,roi in views:
 f=rr['frames'][ix];assert(f['angle'],f['yaw'],f['mode'])==(135,yaw,'base');c=f['camera'];rg=f['bones'];pose=next(x for x in sr['poses']if x['angle']==135);assert pose['meta']['bones']==rg
 geom={k:(trans(v,rg[k])*S,ff)for k,(v,ff)in bone.items()}
 for x in sr['source']:geom[x['id']]=(rd(R,pose['files'][x['id']],'<f4'),rd(R/'reference',x['files']['faces'],'<u4'))
 geom.update(geom2);ras=[fast(*geom[k],roi,c)for k in names];Z=np.stack([q[1]for q in ras]);Q=Z.copy();Q[ki]=fast(*cand['screen'],roi,c)[1];ia,ib=Z.argmax(0),Q.argmax(0);va=np.isfinite(Z.max(0));vb=np.isfinite(Q.max(0))
 x0,y0,x1,y1=roi
 A,B=[np.array(Image.open(O/f'trap-compare-{j}.png').convert('RGBA'))for j in [ix,ix+2]]
 assert all(H(a[::-1].tobytes())==rr['frames'][j]['capture']['sha'] for a,j in [(A,ix),(B,ix+2)])
 A=A[y0:y1,x0:x1];B=B[y0:y1,x0:x1];new=beige(B)&~beige(A);match=new&va&vb&(ia==ki)&(ib<3)
 rows.append({'yaw':yaw,'actualNewBeige':int(new.sum()),'cpuPriorPosteriorNewBoneMatched':int(match.sum())})
 last={}
 for y,x in np.argwhere(match):
  # One per 2x2 pixel cell; no overweighting fine tessellation.
  cell=(int(y)//2,int(x)//2)
  if cell in last:continue
  j=int(ras[ki][0][y,x]);b=ras[ki][2][y,x];g=groups[j];coarse=Fcoarse[j];coarseP=b@Xcoarse[coarse];best=None
  for i in g:
   ff=Fraw[i];pp=parent[ff]
   assert set(map(int,pp))==set(map(int,coarse))
   w=np.array([b[np.flatnonzero(coarse==p)[0]]for p in pp]);assert abs(w.sum()-1)<1e-12
   xraw=w@Xraw[ff];err=np.linalg.norm(xraw-coarseP)/S
   if best is None or err<best[0]:best=(err,i,w,xraw)
  if best is None:continue
  err,i,w,point=best
  if err>2:continue
  last[cell]=True;witnesses.append(dict(yaw=yaw,pixel=[int(x+x0),int(y+y0)],sourceParent=int(i),sourceBary=w.tolist(),sourcePointMm=(point/S).tolist(),coarseParent=j,coarseSourceDistanceMm=float(err),candidateBone=names[ib[y,x]]))
 rows[-1]['retainedSourceWitnesses']=len(last)
print(rows)
(Path('research/20261231-2000/visible-bone-witness2000.json')).write_text(json.dumps(dict(scope=__doc__,rows=rows,witnesses=witnesses,releaseReady=False),indent=2))
