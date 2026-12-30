"""Coupled contact guards: projected prior separating axes allow both
native triangle sheets to move rather than fixing an arbitrary world plane.
Closest-point tangent constraints are relative to the moving triangle,
not a fixed obstacle, when both meshes move. Research only, exact checks
still required."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,vtk,re
from vtk.util.numpy_support import numpy_to_vtk
# load exact source and current references, reuse verified prior setup
P0=Path('../../work0900/results/material-constraints0900.py')
src=P0.read_text()
exec(src[:src.index('part=int(sys.argv')])
# Preserve all owner/seam supports. Start from latest guarded static geometry.
z=np.load(OUT/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S
prefix=Path('../../work0930/results')
parts={str(k):ff[(lab[ff]==k).all(1)]for k in np.unique(lab)}
pinfn=Path('../../work0900/results/material-admm0900.py').read_text()
# use exactly existing source pin policy
exec(pinfn[pinfn.index("pins=rd('sourceIndex')"):pinfn.index('target=[]')].replace('labels','labels').replace('len(B)','len(B)').replace('C!=0',"q['classes']!=0"))
mov=~fix
rows=[];holds=set();meta=[]
# rows use up to four vertex indices and signed scalar weights along n; -1 means constant/fixed.
def add(ids,coef,n,b,kind):
 ids=np.asarray(ids,int);coef=np.asarray(coef,float);n=np.asarray(n,float)
 if N(n)<.9 or not np.isfinite(n).all():return
 keep=(ids>=0)&mov[np.maximum(ids,0)]
 if not keep.any():return
 ids,coef=ids[keep],coef[keep];order=np.argsort(ids);ids,coef=ids[order],coef[order]
 # combine repeated vertex IDs, canonical exact row representation
 uq,iv=np.unique(ids,return_inverse=True);cw=np.zeros(len(uq));np.add.at(cw,iv,coef);sel=np.abs(cw)>1e-12;ids=uq[sel];coef=cw[sel]
 if not len(ids):return
 rows.append((tuple(np.pad(ids,(0,4-len(ids)),constant_values=-1)),tuple(np.pad(coef,(0,4-len(ids)))),tuple(n),min(float(b),0.),kind))
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);return p
# Stock, corrected trap and exact bones
exec(src[src.index('S0=Path'):src.index('clear=np.load')])
exec(src[src.index('atlas=json.load'):src.index('for j,name in enumerate(bo)')].split('assert list(bones)==list(bo)')[0] + '\n' + src[src.index('rig=json.load'):src.index('for j,name in enumerate(bo)')])
# independent closest-point queries; source prior clearance used only to select
# closest obstacle, not to prove signed muscle distance. Recalculate exact on
# guarded baseline.
clear=np.load(O/'root-clearance0830.npz');obs=clear['obstacleNames'];nearest=clear['nearest'];other=clear['other'];bo=clear['boneNames'];bn=clear['boneNearest'];bd=clear['bone']
def cp_constraints(v,f,ids,kind,global_mesh=False,bone=False):
 if not len(ids):return
 p=poly(v,f);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator()
 sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(p) if bone else None
 c=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d2=vtk.reference(0);start=len(rows)
 for j in ids:
  loc.FindClosestPoint(cur[j],c,cell,sub,d2);cp=np.array(c);d=cur[j]-cp;l=float(np.sqrt(float(d2)))
  if l<1e-7:continue # identical/coincident feature exact checks separately
  n=d/l;gap=l
  if bone:
   sg=sd.EvaluateFunction(cur[j]);n*=(-1 if sg<0 else 1);gap=max(sg,0.)
  if global_mesh:
   tri=f[int(cell)];t=v[tri];e=t[1:]-t[0];rhs=(cp-t[0])@e.T;G=e@e.T
   try:bary=np.linalg.solve(G,rhs);w=np.r_[1-bary.sum(),bary];w=np.clip(w,0,1);w/=w.sum()
   except np.linalg.LinAlgError:w=np.array([1.,0,0])
   add(np.r_[j,tri],np.r_[1.,-w],n,-.55*gap,kind)
  else:add([j],[1],n,-.55*gap,kind)
 meta.append({'kind':kind,'rows':len(rows)-start})
limit=float(sys.argv[1]) if len(sys.argv)>1 else 8.
for j,k in enumerate(obs):
 ids=np.flatnonzero(mov&(nearest==j)&(other<limit));v,f=obstacles[str(k)];cp_constraints(v,f,ids,'near-muscle-'+str(k),str(k).startswith('native-'))
for j,k in enumerate(bo):
 ids=np.flatnonzero(mov&(bn==j)&(bd<limit)); 
 if len(ids):cp_constraints(*bone_mesh(str(k)),ids,'near-bone-'+str(k),bone=True)
print('closest',len(rows),flush=True)
# exact failed triangle identities get a shared pair axis. All nine vertex
# differences on the chosen axis must remain positive; those linear
# constraints permit a common translation of the two triangles.
exec(src[src.index('def axis('):src.index('def pair(')])
def pair(aid,bid,a,b,kind):
 z=axis(a,b)
 aa=np.asarray(aid,int);bb=np.asarray(bid,int)
 if z is None or z[1]<=1e-7:
  holds.update(np.r_[aa[aa>=0],bb[bb>=0]].tolist());return
 n,g,_,_=z
 # Keep a strictly positive separating gap <= 20% initial gap.
 # Include all 9 inequalities, not just one previously closest vertex.
 eps=min(g*.2,.0005)
 for i in range(3):
  for j in range(3):
   add([aa[i],bb[j]],[1.,-1.],n,eps-float((a[i]-b[j])@n),kind)
def load(p):return json.load(open(p))
for tag in sys.argv[2:]:
 a0=len(rows)
 for r in load(OUT/(tag+'-contact0900.json'))['rows']:
  for i,k in r['addedPairs']:a=F[i];b=G[k]+nlat;pair(a,b,cur[a],cur[b],'native-pair')
 for r in load(OUT/(tag+'-stock-neighbors0730.json'))['rows']:
  v,f=stock[r['muscle']]
  for i,k in r['addedPairs']:a=ff[i];b=f[k];pair(a,[-1]*3,cur[a],v[b],'stock-'+r['muscle'])
 for r in load(OUT/(tag+'-self-sheet0730.json'))['rows']:
  if 'part'in r:
   f=parts[r['part']]
   for i,k in r['nonadjacent']['addedPairs']:a=f[i];b=f[k];pair(a,b,cur[a],cur[b],'self-'+r['part'])
   for i,k in r['shared']['addedPairs']:holds.update(np.r_[f[i],f[k]].tolist())
  else:
   f,g=[parts[x]for x in r['pair']]
   for i,k in r['addedPairs']:a=f[i];b=g[k];pair(a,b,cur[a],cur[b],'internal-'+str(r['pair']))
 for r in load(OUT/(tag+'-bone0730.json'))['rows']:
  risk=set()
  for k in ['restRelative','priorPoseRelative']:risk.update(r[k].get('violationIDs',[])+r[k].get('unresolvedIDs',[]))
  if risk:
   ids=np.unique(ff[list(risk)]);ids=ids[mov[ids]];cp_constraints(*bone_mesh(r['bone']),ids,'risk-bone-'+r['bone'],bone=True)
 print('prior failures',tag,len(rows)-a0,'holds',len(holds),flush=True)
 # exact corrected trap has zero added for known high.
# retain all unique inequalities, strongest if exact repeated coefficients
uniq={}
for i,c,n,b,k in rows:
 key=(i,c,n)
 if key not in uniq or b>uniq[key][0]:uniq[key]=(b,k)
I=np.array([k[0]for k in uniq],np.int32);C=np.array([k[1]for k in uniq]);V=np.array([k[2]for k in uniq]);B=np.array([v[0]for v in uniq.values()]);hold=np.array(sorted(holds & set(np.flatnonzero(mov))),np.int32)
assert np.isfinite(B).all()and(B<=0).all()
np.savez_compressed(prefix/'joint-constraints0930.npz',index=I,coef=C,normal=V,bound=B,hold=hold,priorSHA=H(raw.tobytes()))
kind={}
for _,k in uniq.values():kind[k]=kind.get(k,0)+1
r={'scope':__doc__,'rows':len(I),'coupled':int(((I>=0).sum(1)>1).sum()),'holds':len(hold),'nodes':len(np.unique(I[I>=0])),'kinds':kind,'priorSHA':H(raw.tobytes()),'releaseReady':False}
(prefix/'joint-constraints0930.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2),flush=True)
