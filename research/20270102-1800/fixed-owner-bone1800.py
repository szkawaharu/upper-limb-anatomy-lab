"""Reproducible audit of true raw + virtual attachment points at measured 135.
Check source reserve against every 82 bone surfaces. BBox excludes only if
both source and deformed point are outside the padded bone box; source
penetration at a point outside the box is impossible. Does not audit the
free muscle surface or certify continuous or real-device behaviour."""
from pathlib import Path
import json,hashlib,importlib.util,re,numpy as np,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
S=.00555; R=Path('/tmp/stock-midpoint0030'); P=Path('../grid1500/deltoid-raw'); OUT=Path('../grid1800')
H=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py'); nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
sr=json.load(open(R/'receipt.json')); raw=json.load(open(P/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def rigid(X,k):
 q=rig.get(k);return Rotation.from_quat(q['q']).apply(X-np.array(q['rest'])/S)+np.array(q['p'])/S if q else X.copy()
def inverse(Y,k):
 q=rig.get(k);return Rotation.from_quat(q['q']).inv().apply(Y-np.array(q['p'])/S)+np.array(q['rest'])/S if q else Y.copy()
def arr(path,dtype):
 return np.fromfile(path,dtype)
groups=[]
for k in ['v60DeltMid','v60DeltPost']:
 row=next(x for x in raw['rows']if x['id']==k);assert row['a']=='scapula' and row['b']=='humerus' and row['sourceExact'] and row['materialOK']
 s=next(x for x in sr['source']if x['id']==k);f=s['files']
 for q in ['rest','weights']:
  assert H((R/'reference'/f[q]['name']).read_bytes())==f[q]['sha']
 X=arr(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;parent=arr(P/f'{k}-parent.bin','<u4');w=arr(R/'reference'/f['weights']['name'],'<f4');V=arr(R/'reference'/f['rest']['name'],'<f4').astype(float).reshape(-1,3)/S
 assert len(X)==len(parent) and len(w)==len(V)
 for name,v,weights in [('raw',X,w[parent]),('virtual',V,w)]:
  for value,owner in [(0,'scapula'),(1,'humerus')]:
   X0=v[weights==value]; Y0=rigid(X0,owner)
   groups.append((k,name,owner,X0,Y0))
rows=[];excluded=[];identities=[]
for name,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;sha=H(p.read_bytes());assert sha==ix[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);BV=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 low,high=BV.min(0)-1,BV.max(0)+1;identities.append({'bone':name,'sha256':sha})
 with nd.Mesh(BV,BF)as M:
  for k,category,owner,X,Y in groups:
   Z=inverse(Y,name);src=((X>=low)&(X<=high)).all(1);dst=((Z>=low)&(Z<=high)).all(1);sel=src|dst
   if not sel.any():excluded.append([k,category,owner,name]);continue
   ds,_,_,fs,_=M.query(X[sel],threads=3);d,_,_,fl,_=M.query(Z[sel],threads=3);ex=np.maximum(-d,0)-np.maximum(-ds,0);unc=((fs!=0)&(abs(ds)>1e-6))|((fl!=0)&(abs(d)>1e-6))
   rows.append(dict(muscle=k,category=category,owner=owner,bone=name,groupPoints=len(X),queried=int(sel.sum()),aboveP1=int((ex>.1).sum()),uncertain=int(unc.sum()),maxExtraMm=float(ex.max(initial=0)),maxDepthMm=float(np.maximum(-d,0).max(initial=0))))
 print(name,sum(q['aboveP1']for q in rows),flush=True)
r=dict(scope=__doc__,bones=len(bones),sourceIdentities=identities,groups=[dict(muscle=k,category=c,owner=o,count=len(X),sourceSHA=H(X.tobytes()),rigidSHA=H(Y.tobytes()))for k,c,o,X,Y in groups],rows=rows,bboxExcluded=excluded,totals={k:sum(r[k]for r in rows)for k in ['queried','aboveP1','uncertain']},releaseReady=False)
OUT.mkdir(exist_ok=True);(OUT/'fixed-owner-bone1800.json').write_text(json.dumps(r,indent=2)+'\n');print(r['totals'],flush=True)
