"""Sample contiguous conservative source-relative bone-depth path for
actual source-ray soft guide points. Keep unchanged rig, true owners,
all 82 original closed bones. This is a target guide, not a safe map."""
from pathlib import Path
import json,hashlib,importlib.util,re,numpy as np,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();rows=json.load(open(G/'mid-ray-target2200.json'))['rows'];X=np.asarray([r['source']for r in rows]);Y=np.asarray([r['current']for r in rows]);# Larger independent soft guide capped at 10 mm, still every bone depth sample.
target=[]
r0=json.load(open('../actual-alpha5-webkit2200/receipt.json'));f=next(x for x in r0['frames']if x['yaw']==45 and x['mode']=='candidate');c=f['camera'];view=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);view/=np.linalg.norm(view)
for a in rows:
 d=np.asarray(a['bonePoint'])+view*max(a['alongMm'],.2)-np.asarray(a['current']);d*=min(1.,10./max(np.linalg.norm(d),1e-12));target.append(d)
delta=np.asarray(target)
R=Path('/tmp/stock-component1000');rig=next(a['meta']['bones']for a in json.load(open(R/'receipt.json'))['poses']if a['angle']==135);atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={a['id']:a for a in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
alpha=np.ones(len(X));reason=['']*len(X);br=[]
for bone,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[p.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();out=rd.GetOutput();v=vtk_to_numpy(out.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(out.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(out)
 q=rig.get(bone);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);bR=np.asarray(q['rest'])/S if q else np.zeros(3)
 a=rot.inv().apply(Y-bp)+bR;b=a+rot.inv().apply(delta);lo=V.min(0)-.1;hi=V.max(0)+.1;sel=np.flatnonzero(((np.minimum(a,b)<=hi)&(np.maximum(a,b)>=lo)).all(1))
 if not len(sel):continue
 M=nd.Mesh(V,F);ds,_,_,fl,_=M.query(X[sel],threads=3);d0,_,_,f0,_=M.query(a[sel],threads=3);assert not np.any(((fl!=0)&(np.abs(ds)>1e-6))|((f0!=0)&(np.abs(d0)>1e-6)));reserve=np.maximum(-ds,0);start=np.maximum(-d0,0)-reserve;lim=np.maximum(.085,start+1e-6);reach=np.ones(len(sel),bool);safe=np.ones(len(sel))
 for t in np.arange(1,33)/32:
  j=np.flatnonzero(reach)
  if not len(j):break
  dd,_,_,ff,_=M.query(a[sel[j]]+t*(b[sel[j]]-a[sel[j]]),threads=3);bad=(np.maximum(-dd,0)-reserve[j]>lim[j])|((ff!=0)&(np.abs(dd)>1e-6));k=j[bad]
  if len(k):
   lower=np.full(len(k),t-1/32);upper=np.full(len(k),t)
   for _ in range(6):
    c=(lower+upper)/2;v0=a[sel[k]]+c[:,None]*(b[sel[k]]-a[sel[k]]);dv,_,_,fv,_=M.query(v0,threads=3);bb=(np.maximum(-dv,0)-reserve[k]>lim[k])|((fv!=0)&(np.abs(dv)>1e-6));upper[bb]=c[bb];lower[~bb]=c[~bb]
   safe[k]=lower;reach[k]=False
 M.close();update=safe<alpha[sel]
 for i,k in zip(sel[update],safe[update]):alpha[i]=k;reason[i]=bone
 br.append(dict(bone=bone,queries=len(sel),limited=int((safe<1).sum()),minimum=float(safe.min(initial=1))))
for i,r in enumerate(rows):
 r.update(safeAlpha=float(max(0,alpha[i]-(.01 if alpha[i]<1 else 0))),limitingBone=reason[i],safeDelta=(delta[i]*max(0,alpha[i]-(.01 if alpha[i]<1 else 0))).tolist())
q=dict(scope=__doc__,rows=rows,byBone=br,summary={k:dict(count=len(r),full=sum(a['safeAlpha']==1 for a in r),usable=sum(a['safeAlpha']>.1 for a in r),meanAlpha=float(np.mean([a['safeAlpha']for a in r])))for k in ['v60DeltMid','v60DeltPost']for r in [[a for a in rows if a['muscle']==k]]},releaseReady=False);(G/'ray-safe-guide10mm2200.json').write_text(json.dumps(q,indent=2));print(q['summary'],br)
