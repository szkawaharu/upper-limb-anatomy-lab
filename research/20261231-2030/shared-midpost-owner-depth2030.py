"""Measure exact inherited raw and virtual scapula/humerus owner positions
against every closed source bone in actual 135° rig. If a fixed point's
extra depth exceeds 0.1mm, surface-only joint optimization cannot correct
that point under unchanged owner and rig. No bone motion or owner change."""
from pathlib import Path
import numpy as np,json,hashlib,re,importlib.util,vtk,sys
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');G=Path('../grid2030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
sr=json.load(open(R/'receipt.json'));rig=next(x['meta']['bones'] for x in sr['poses'] if x['angle']==135)
mode=sys.argv[1]if len(sys.argv)>1 else 'stock'
if mode!='stock':
 data=json.load(open('research/20261231-0800/gh-'+mode+'-input0800.json'))
 alt=next(x for x in data['rows']if x['angle']==135 and x['plane']==90 and x.get('axial',0)==0)
 # Explicitly substitute only measured alternative pose bones; unaffected bones unchanged.
 rig={**rig,**alt['bones']}
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']}
html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
parts=[]
def tx(X,owner):
 q=rig[owner];return Rotation.from_quat(q['q']).apply(X-np.asarray(q['rest'])/S)+np.asarray(q['p'])/S
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 st=next(x for x in sr['source']if x['id']==k);w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;c=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S
 for group,x,weight in [('raw',X,w[p]),('virtual',c,w)]:
  for o,owner in [(0,'clavicle'if k=='v60DeltAnt'else'scapula'),(1,'humerus')]:
   mask=weight==o;ids=np.flatnonzero(mask);parts.append(dict(k=k,group=group,owner=owner,X=x[ids],Y=tx(x[ids],owner),ids=ids))
rows=[];witnesses=[]
for bone,fn in bones.items():
 f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==idmap[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(f));rd.Update();a=rd.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a)
 q=rig.get(bone);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();p=np.asarray(q['p'])/S if q else np.zeros(3);r=np.asarray(q['rest'])/S if q else np.zeros(3)
 lo=V.min(0);hi=V.max(0);M=nd.Mesh(V,F)
 for a0 in parts:
  X,Y=a0['X'],a0['Y'];Z=rot.inv().apply(Y-p)+r;ids=np.flatnonzero(((Z>=lo)&(Z<=hi)).all(1));d=np.zeros(len(ids));src=np.zeros(len(ids))
  if len(ids):
   d,_,_,flag,_=M.query(Z[ids],threads=3);src,_,_,fs,_=M.query(X[ids],threads=3);assert not np.any(((flag!=0)&(np.abs(d)>1e-6))|((fs!=0)&(np.abs(src)>1e-6)))
  dep=np.maximum(-d,0)-np.maximum(-src,0);bad=np.flatnonzero(dep>.1);rec=dict(muscle=a0['k'],group=a0['group'],owner=a0['owner'],otherBone=bone,pins=len(X),queries=len(ids),bad=int(len(bad)),maxExtraMm=float(dep.max(initial=0)));rows.append(rec)
  for j in bad:witnesses.append(dict(**{k:v for k,v in rec.items()if k not in ['pins','queries','bad','maxExtraMm']},id=int(a0['ids'][ids[j]]),source=X[ids[j]].tolist(),pose=Y[ids[j]].tolist(),extraMm=float(dep[j])))
 M.close()
out=dict(scope=__doc__,angle=135,mode=mode,bones=82,totalPins=sum(len(x['X'])for x in parts),bad=sum(r['bad']for r in rows),maxExtraMm=max(r['maxExtraMm']for r in rows),nonzero=[r for r in rows if r['bad']],witnesses=witnesses,releaseReady=False);(G/('shared-midpost-owner-depth2030-'+mode+'.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='witnesses'})
