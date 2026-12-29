"""Compare exact 85–87 original source with smooth continuation of
previously verified 87° free-node correction. No fixed attachment changes.
Absolute shape and rest-relative severity preliminary sampled screen only."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.spatial.transform import Rotation
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
p=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');assert hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
z=np.load(p);X=z['rest'];F=z['sourceFaces'];C=z['classes'];A=z['anglesDeg'];B=z['nodesWorldFloat32'];i=np.searchsorted(A,87);assert A[i]==87
g=np.fromfile('/tmp/final-guard0600/corrected-87.f32','<f4').reshape(-1,3);m=json.load(open('/tmp/final-guard0600/corrected-manifest.json'));assert H(g.tobytes())==m['rows'][0]['sha'];assert H(B[i].tobytes())==m['rows'][0]['baseSHA'];delta=g.astype(float)/S-B[i].astype(float)/S;I=np.flatnonzero((delta!=0).any(1));assert not C[I].any()
R={round(r['elev']*32):r['bones']for r in json.load(open('replay/rig090_0500.json'))['rows']if r['plane']==90};r0=Rotation.from_quat(R[87*32]['clavicle']['q'])
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);t=X[F]-ctr;V0=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
def metric(v):
 v=v.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/L;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/AA;t=v[F]-ctr;vol=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6/V0;return er,ar,float(vol)
bad=lambda a:(a<.5)|(a>2);sev=lambda a:np.maximum(.5-a,0)+np.maximum(a-2,0)
ks=np.flatnonzero((A>=85)&(A<=87));rows0=[metric(B[j])for j in ks];out={'scope':__doc__,'sourceSHA':hashlib.file_digest(open(p,'rb'),'sha256').hexdigest(),'final87SHA':H(g.tobytes()),'freeNodes':I.tolist(),'trials':[],'releaseReady':False}
for name in ['world-constant','clavicle-transport','world-cubic-ramp','clavicle-cubic-ramp']:
 rows=[];V=[]
 for j,(be,ba,bv)in zip(ks,rows0):
  a=A[j];d=delta[I];t=(a-85)/2;w=t*t*(3-2*t)if 'ramp'in name else 1
  if 'clavicle'in name:d=Rotation.from_quat(R[round(a*32)]['clavicle']['q']).apply(r0.inv().apply(d))
  v=B[j].copy();v[I]=((v[I].astype(float)/S+w*d)*S).astype('<f4');assert np.array_equal(v[C!=0],B[j,C!=0])
  if a==87:assert np.array_equal(v,g)
  er,ar,vol=metric(v);r={'angle':float(a),'baseBadEdge':int(bad(be).sum()),'baseBadFace':int(bad(ba).sum()),'badEdge':np.flatnonzero(bad(er)).tolist(),'badFace':np.flatnonzero(bad(ar)).tolist(),'newEdges':int((bad(er)&~bad(be)).sum()),'newFaces':int((bad(ar)&~bad(ba)).sum()),'worseEdges':int((sev(er)>sev(be)+1e-9).sum()),'worseFaces':int((sev(ar)>sev(ba)+1e-9).sum()),'volume':vol};rows.append(r);V.append(v[I])
 p0=P('results')/f'lower-{name}0630.npz';np.savez_compressed(p0,index=I,angles=A[ks],position=np.stack(V),sourceSHA=out['sourceSHA']);o={'name':name,'sha':hashlib.file_digest(open(p0,'rb'),'sha256').hexdigest(),'rows':rows,'summary':{'frames':len(rows),'maxBadEdge':max(len(r['badEdge'])for r in rows),'maxBadFace':max(len(r['badFace'])for r in rows),'totalBadEdge':sum(len(r['badEdge'])for r in rows),'totalBadFace':sum(len(r['badFace'])for r in rows),'maxNewEdge':max(r['newEdges']for r in rows),'maxNewFace':max(r['newFaces']for r in rows),'maxWorseEdge':max(r['worseEdges']for r in rows),'maxWorseFace':max(r['worseFaces']for r in rows),'volume':[min(r['volume']for r in rows),max(r['volume']for r in rows)]}};out['trials'].append(o);print(name,o['summary'],flush=True);P('results/lower-trials0630.json').write_text(json.dumps(out,indent=2))
