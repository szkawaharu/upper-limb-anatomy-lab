"""Finite conforming-source point guard for every active LP step.
Uses sampled vertex/edge/centroid points, immutable atlas and source
reserve; strict 0.1 mm signed-depth gate. Independent full-surface
numerical bound remains mandatory. This is not continuous proof."""
from pathlib import Path
class DenseStepGuard:
 def __init__(self):
  q=json.load(open(D/(seed+'-part')/'receipt.json'));P=D/(seed+'-part');X=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);F0=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3)
  assert H(X.tobytes())==q['sourceMmSHA']and H(F0.tobytes())==q['facesSHA'];E=np.unique(np.sort(F0[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
  self.X=np.unique(np.r_[X,X[E].mean(1),X[F0].mean(1)],axis=0);self.j,self.w=g.weights(self.X,lo,n,h);self.current=[];self.started=False;self.stepCounter=0;self.totalQueries=0
  # Load every bone's bounds; create native query objects on demand to
  # avoid retaining irrelevant bone BVHs. Reuse existing confirmed B.
  self.old={b.b:b for b in B};self.all=[]
  for k,fn in bones.items():
   p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=r.GetOutput();vv=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(vv[:,0]+14),1.70/S+vv[:,2]-1341,vv[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4')
   # Only retain the local bounds plus data for bones overlapping the
   # initial posed surface expanded by a conservative 4 mm margin.
   rot=Rotation.from_quat(rig[k]['q'])if k in rig else Rotation.identity();p0=np.array(rig[k]['p'])/S if k in rig else np.zeros(3);rest=np.array(rig[k]['rest'])/S if k in rig else np.zeros(3)
   w0=rot.inv().apply(Y-p0)+rest;low,high=v.min(0),v.max(0)
   if np.any(w0.max(0)+4<low)or np.any(w0.min(0)-4>high):continue
   if k in self.old:bb=self.old[k]
   else:
    assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);bb=SimpleNamespace(b=k,V=v,F=f,rot=rot,p=p0,rest=rest,mesh=nd.Mesh(v,f));bb.back=lambda x,b=bb:b.rot.inv().apply(x-b.p)+b.rest
    bb.query=lambda x,b=bb:b.mesh.query(x,threads=3)[:4]
   self.all.append((bb,low,high))
  print('dense guard source samples',len(self.X),'bone AABB candidates',len(self.all),flush=True)
 def setup(self,U,trust,inequality):
  self.started=True;self.stepCounter+=1;self.current=[];active=np.zeros(len(U),bool);active[np.asarray(m.localCols)//3]=True;ids=np.flatnonzero((active[self.j]&(self.w>1.e-14)).any(1));A=self.j[ids];W=self.w[ids];V=np.einsum('ij,ijk->ik',W,U[A]);rows=[]
  for b,bl,bh in self.all:
   local=b.back(V);pad=np.sqrt(3)*trust+.001;sel=np.flatnonzero(((local>=bl-pad)&(local<=bh+pad)).all(1))
   if not len(sel):continue
   dx,_,_,fl=b.query(self.X[ids[sel]]);dp,fi,bc,flag=b.query(local[sel]);self.totalQueries+=2*len(sel)
   assert not np.any(((fl!=0)&(np.abs(dx)>1e-6))|((flag!=0)&(np.abs(dp)>1e-6)))
   res=np.maximum(-dx,0);slack=dp+res+.1;crit=np.flatnonzero(slack<pad+.025);assert np.min(slack,initial=0)>=-1e-7
   # For point safety, samples not selected have > maximum possible
   # displacement reserve (Lipschitz point bound). No relaxed threshold.
   k=sel[crit];j=A[k];w=W[k];qq=local[k];d=dp[crit];f=fi[crit];bc=bc[crit];res=res[crit];slack=slack[crit];flag=flag[crit]
   if len(k):
    self.current.append((b,j,w,res))
    near=np.einsum('ij,ijk->ik',bc,b.V[b.F[f]]);dr=qq-near;norm=np.linalg.norm(dr,axis=1);ok=(norm>1e-9)&(flag==0);G=b.rot.apply(dr/np.maximum(norm[:,None],1e-15)*np.sign(d[:,None]))
    for i in np.flatnonzero(ok):
     c=3*j[i,:,None]+np.arange(3);vv=-w[i,:,None]*G[i];inequality(c.ravel(),vv.ravel(),max(0.,float(slack[i])-.0015))
   rows.append(dict(bone=b.b,activePoints=len(sel),guardPoints=len(k),minSlackMm=float(slack.min(initial=1)),linearRows=int(ok.sum())if len(k)else 0))
  return rows
 def check(self,U):
  bad=0;unresolved=0;worst=0.;rows=[]
  for b,j,w,res in self.current:
   Q=b.back(np.einsum('ij,ijk->ik',w,U[j]));d,_,_,fl=b.query(Q);self.totalQueries+=len(j);extra=np.maximum(-d,0)-res
   n=int((extra>.1).sum());u=int(((fl!=0)&(np.abs(d)>1.e-6)).sum());mx=float(extra.max(initial=0));bad+=n;unresolved+=u;worst=max(worst,mx);rows.append(dict(bone=b.b,checked=len(j),adverse=n,unresolved=u,maxExtraMm=mx))
  return dict(bad=bad,unresolved=unresolved,maxExtraMm=worst,rows=rows,step=self.stepCounter)
 def close(self):
  for b,_,_ in self.all:
   if b.b not in self.old:b.mesh.close()
