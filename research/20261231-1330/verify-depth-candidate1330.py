"""Independent actual encoded split replay of source-relative bidirectional
closed point clearance for any named candidate. Previous diagnostic source
and initial exact encoded inputs independently rerun with native BVH;
actual rounded candidate remeasured and checked with independent VTK
unsigned distance + enclosure on deterministic samples. No triangle,
continuum, anatomical or physical-device claim."""
from pathlib import Path
import numpy as np,sys,json,hashlib,importlib.util
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
wd=load('wd','research/20261231-1330/whole-depth1330.py');nd=load('nd','research/20261231-1330/native-depth1330.py');O=Path('../grid1300');L=Path('../grid1200');D=Path('../grid1330');H=lambda b:hashlib.sha256(b).hexdigest();mode=sys.argv[1];prefix=sys.argv[2];k=f'{prefix}-native-serratus-{mode}-h12';N=[len(np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4'))//3,len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3];names=[mode,'serratus'];roots=[L,O];base=[f'commoncoarsecover-{mode}-h12-p000-w5','serratus-canonical-chart-h12'];target=[k+'-lat',k+'-serratus'];F=[];X=[];Y=[];Z=[];identity=[]
for i in range(2):
 root=roots[i];a=root/(base[i]+'-part');b=root/(target[i]+'-part');qa=json.load(open(a/'receipt.json'));qb=json.load(open(b/'receipt.json'));name=names[i]
 assert qa['facesSHA']==qb['facesSHA']and qa['sourceMmSHA']==qb['sourceMmSHA']and not(qb['edgeViolations']or qb['areaViolations']);F.append(np.fromfile(a/f'{name}-faces.bin','<u4').reshape(-1,3));X.append(np.fromfile(a/f'{name}-source-mm.bin','<f8').reshape(-1,3));Y.append(np.fromfile(a/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555);Z.append(np.fromfile(b/f'{name}-decoded.bin','<f8').reshape(-1,3)/.00555);identity.append({'source':qa['sourceMmSHA'],'baseline':qa['decodedSHA'],'target':qb['decodedSHA'],'faces':qa['facesSHA']})
rows=[]
for i in range(2):
 j=1-i;ds=[];flags=[];checks=[]
 for label,V in zip(['source','initial','candidate'],[X,Y,Z]):
  a=V[i][:N[i]]
  with nd.Mesh(V[j],F[j])as mesh:d,f,b,flag,w=mesh.query(a)
  assert not np.any((flag!=0)&(np.abs(d)>.001)),np.unique(flag,return_counts=True);flags.append({'stage':label,'ambiguous':int(np.any(flag!=0)),'flagCounts':{str(int(v)):int((flag==v).sum())for v in np.unique(flag)},'windingOverOne':int((w>1).sum())})
  if label=='candidate':
   S=wd.surf(V[j],F[j]);assert wd.vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(S[0]);
   # independent enclosure/nearest-cell for all selected new/worsened
   # points near .1 threshold and full spread, plus deepest.
   ids=np.flatnonzero(np.abs(d)>.1);sel=np.unique(np.r_[ids[::max(1,len(ids)//400)],np.argsort(d)[:50]])
   check=wd.check(S,a,d,sel);checks.append(check)
  ds.append(d)
 a,b,c=ds;dep=np.maximum(-c,0)-np.maximum(-a,0);old=np.maximum(-b,0)-np.maximum(-a,0);q={'query':names[i],'target':names[j],'baseline':wd.describe(a,b),'candidate':wd.describe(a,c),'newAdverse':int(((dep>.1)&(old<=.1)).sum()),'cleared':int(((dep<=.1)&(old>.1)).sum()),'flags':flags,'independentCandidateChecks':checks};rows.append(q);print(q,flush=True)
(D/(k+'-encoded-depth.json')).write_text(json.dumps({'scope':__doc__,'mode':mode,'prefix':prefix,'identities':identity,'rows':rows,'releaseReady':False},indent=2))
