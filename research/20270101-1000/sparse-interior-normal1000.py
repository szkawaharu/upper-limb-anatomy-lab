"""Compare interpolated surface normals at triangle interiors, not just
retained vertices. Sample every face centroid and three 1/2,1/4,1/4 interior
locations in both directions on the already exact same surface."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,time
D=Path('../grid1000/sparse-payload');R=Path('research/20270101-1000');m=json.load(open(D/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def load(row):
 P=(np.fromfile(D/row['hi'],'<f4').astype('f8')+np.fromfile(D/row['lo'],'<f4').astype('f8')).reshape(-1,3)
 F=np.fromfile(D/row['f'],'<u4').reshape(-1,3);assert H(P.tobytes())==row['decodedSHA']and H(F.tobytes())==row['facesSHA']
 ns={k:np.fromfile(D/(row['mode']+'-'+k+'-normal.bin'),'<f4').astype('f8').reshape(-1,3)for k in ('area','angle','coherent','fastcoherent')}
 return P/.00555,F,ns
a,b=map(load,m['rows'][:2])
def norm(z):
 l=np.linalg.norm(z,axis=1);assert np.all(l>0);return z/l[:,None]
def desc(x):
 return dict(count=len(x),percentiles=dict(zip(['p50','p90','p95','p99','p999','max'],np.quantile(x,[.5,.9,.95,.99,.999,1]).tolist())),above={str(k):int((x>k).sum())for k in [.1,1,5,10,20,30]})
rows=[]
for name,(P,F,N),(Q,G,M) in [('full-to-sparse',a,b),('sparse-to-full',b,a)]:
 out={k:[]for k in N};worst=0.;amb=0
 with nd.Mesh(Q,G)as mesh:
  for weights in ([1/3]*3,[.5,.25,.25],[.25,.5,.25],[.25,.25,.5]):
   w=np.array(weights)
   for i in range(0,len(F),40000):
    f=F[i:i+40000];p=np.einsum('j,ijk->ik',w,P[f]);d,fi,bc,flag,_=mesh.query(p,threads=4)
    worst=max(worst,float(abs(d).max()));amb+=int((abs(d)>1e-8).sum());assert abs(d).max()<1e-8
    for k in N:
     x=norm(np.einsum('j,ijk->ik',w,N[k][f]));y=norm(np.einsum('ij,ijk->ik',bc,M[k][G[fi]]));t=np.degrees(np.arctan2(np.linalg.norm(np.cross(x,y),axis=1),np.einsum('ij,ij->i',x,y)));out[k].append(t)
 s=dict(direction=name,maxDistanceMm=worst,nonzeroBeyond1e8=amb,normalDelta={k:desc(np.concatenate(v))for k,v in out.items()});rows.append(s);print(s,flush=True)
(R/'sparse-interior-normal1000.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
