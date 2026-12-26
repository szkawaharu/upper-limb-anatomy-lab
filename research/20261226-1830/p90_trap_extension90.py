"""Native p90 upper-trapezius 80–90 extension from exact80° own-qualified join.
Preserve original source pins, previous 1896 full clavicle weight, and prior
C1 free-vertex correction. Static shape and source-relative sampled bone
contact only; continuous and whole-body checks remain necessary."""
from pec_chart2030 import *
import transport_common1530 as tc
O=P('recovery1226-1830/work/next90');T=P('recovery1226-1730/work/next80');src=Chart('trap');old=PecChart(T/'1730-p90-trap-0-80-final-joined.npz');X,F,C=src.X,src.F,src.C;assert np.array_equal(old.X,X)and np.array_equal(old.F,F)and np.array_equal(old.C,C)
# Reuse the complete hash-pinned p57 chart chain, every exact source knot.
chain=J(P('recovery1100/work/1100-qualified-shoulder-chain.json'))
for row in chain['rows']:
 srcTail=P(row['file']);assert H(srcTail)==row['SHA']; zTail=np.load(srcTail)
 assert np.array_equal(zTail['rest']+zTail['center'],src.X)and np.array_equal(zTail['sourceFaces'],src.F)and np.array_equal(zTail['nodesWorldFloat32'][0],src.Q[-1])and zTail['anglesDeg'][0]==src.A[-1]
 src.A=np.r_[src.A,zTail['anglesDeg'][1:]];src.Q=np.concatenate([src.Q,zTail['nodesWorldFloat32'][1:]]);print('source join',row['range'],flush=True)
src.steps=np.rint(src.A*32).astype(int);src.world_cache={}
w=np.load('user-review-1222/0730/0930-nearby-plane-fixed-weight.npz')['weight'];R={(x['plane'],round(x['elev']*32)):x['bones']for x in J(O/'1830-rig-plane90-90-dense.json')['rows']}
A=src.A[(src.A>=80)&(src.A<=90)];assert A[0]==80 and A[-1]==90;steps=np.rint(A*32).astype(int);Q=[]
def raw(st):
 q=src.world(int(st));a=R[57,st]['clavicle'];b=R[90,st]['clavicle'];d=Rotation.from_quat(b['q']).apply(Rotation.from_quat(a['q']).inv().apply(q-np.array(a['p'])/s))+np.array(b['p'])/s-q;v=q+w[:,None]*d;v[C==1]=X[C==1];v[C==2]=Rotation.from_quat(b['q']).apply(X[C==2]-np.array(b['rest'])/s)+np.array(b['p'])/s
 vf=(v*s).astype('<f4');vf[1896]=(vf[1896].astype(float)+(1-w[1896])*d[1896]*s).astype('<f4');return vf
d0=old.Q[-1].astype(float)-raw(steps[0]).astype(float);ids=np.flatnonzero(N(d0)>0);assert not C[ids].any()
for st in steps:
 vf=raw(st);vf[ids]=(vf[ids].astype(float)+d0[ids]).astype('<f4');Q.append(vf)
Q=np.stack(Q);assert np.array_equal(Q[0],old.Q[-1]),float(N(Q[0]-old.Q[-1]).max()/s)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);E=E[L>=.5];L=L[L>=.5];A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);q=X[F]-ctr;V0=float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6);rows=[]
for k,e in enumerate(A):
 v=Q[k].astype(float)/s;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0;er=N(v[E[:,1]]-v[E[:,0]])/L;x=v[F]-ctr;vol=float(np.einsum('ij,ij->i',x[:,0],np.cross(x[:,1],x[:,2])).sum()/(6*V0));rows.append(dict(elev=float(e),areaBad=np.flatnonzero((ar<.5)|(ar>2)).tolist(),edgeBad=np.flatnonzero((er<.5)|(er>2)).tolist(),area=[float(ar.min()),float(ar.max())],volume=vol))
p=O/'1830-p90-trap-80-90-initial.npz';np.savez_compressed(p,rest=X,sourceFaces=F,classes=C,anglesDeg=A,nodesWorldFloat32=Q);rec=dict(scope=__doc__,candidateSHA=H(p),priorSHA=H(old.path),sourceSHA=H(src.path),rigSHA=H(O/'1830-rig-plane90-90-dense.json'),previousC1Vertices=ids.tolist(),changedFaceIds=list(range(len(F))),rows=rows,allStatic=not any(x['areaBad']or x['edgeBad']or not .95<=x['volume']<=1.05 for x in rows));p.with_suffix('.json').write_text(json.dumps(rec,indent=2));print('shape',rec['allStatic'],'bad',sum(len(x['areaBad'])+len(x['edgeBad'])for x in rows),'vol',min(x['volume']for x in rows),max(x['volume']for x in rows),H(p),flush=True)
bones=tc.a.bones.copy()
for a in tc.broad.manifest:
 if a['id'] not in [f'C{k}'for k in range(1,8)]:continue
 pp=tc.broad.ROOT/'__trusted_atlas'/a['file'];data=pp.read_bytes();assert len(data)==a['bytes']and hashlib.sha1(('blob '+str(len(data))+'\0').encode()+data).hexdigest()==a['sha'];v,f=tc.broad.raw(pp);bones[a['id']]=tc.broad.StaticBone(a['id'],v,f)
def query(b,x):
 d=N(np.maximum(np.maximum(b.lo-x,x-b.hi),0));i=np.flatnonzero(d==0)
 if len(i):d[i]=b.signed(x[i])
 return d
basepts=np.r_[X,X[F].mean(1)];base={n:np.maximum(-query(b,basepts),0)for n,b in bones.items()};out=[]
for k,e in enumerate(A):
 if e%1!=0:continue
 st=steps[k];v=Q[k].astype(float)/s;pts=np.r_[v,v[F].mean(1)];row=dict(elev=float(e),bones={})
 for n,b in bones.items():
  if n in ['clavicle','scapula','humerus']:
   z=R[90,st][n];q=Rotation.from_quat(z['q']).inv().apply(pts-np.array(z['p'])/s)+np.array(z['rest'])/s
  else:q=pts
  d=np.maximum(-query(b,q),0)-base[n];row['bones'][n]=dict(over010=int((d>.1).sum()),maxMm=float(d.max(initial=0)),witness=np.flatnonzero(d>.1).tolist())
 out.append(row);print(e,[(n,x['over010'],round(x['maxMm'],3))for n,x in row['bones'].items()if x['over010']or x['maxMm']>.04],flush=True)
 (O/'1830-p90-trap-80-90-contact-sampled.json').write_text(json.dumps(dict(scope='Source relative vertex/triangle-center samples only',candidateSHA=H(p),rows=out),indent=2))
