"""H4 exact owner-equation nullspace feasibility trial at original105
pose, nested warm H8 field. Only a proven nullspace direction of the
existing equations is added to two chart nodes. Never changes owner
assignments or original fixed point positions. Local necessary residual
test, independent material/whole-bone checks separate."""
from pathlib import Path
import itertools
from types import SimpleNamespace
s=Path('research/20261231-1530/middle-owner-support-resolution1530.py').read_text()
exec(compile(s[:s.index("rows=[];prime=")],'h4-base','exec'))
gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')])
gs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')])
baseTag='middle-separate-a105-h8-warm1530-ray3-boneguard1530-boneguard1530';z=np.load(D/(baseTag+'.npz'));h=4.;lo=np.floor(W.min(0)/h)*h-h;hi=np.ceil(W.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
assert np.all(node.min(0)>=z['lo']) and np.all(node.max(0)<=z['lo']+(z['n']-1)*8)
ji,wi=weights(node,z['lo'],z['n'],8.);Y=np.einsum('ij,ijk->ik',wi,z['field'][ji]);q=json.load(open(G/'middle-support-nullspace1530.json'))['rows'][0];assert q['h']==4 and q['exactRationalRank']==84 and q['nullspaceDim']==1
basis=q['nullspaceBasis'][0];B=np.zeros(len(Y))
for k0,v in basis.items():B[int(k0)]=float(Q(v))
Raw= W[raw];Virt=C[w==1].astype(float)/S0;ownerPts=np.r_[Raw,Virt];oj,ow=weights(ownerPts,lo,n,h);fix=np.unique(oj[ow>1e-12]);assert len(fix)==85
rigid=trans(node,rig['scapula']);assert np.max(np.abs(Y[fix]-rigid[fix]))<1e-9;Y[fix]=rigid[fix]
assert np.max(np.abs(np.einsum('ij,ij->i',ow,B[oj])))<1e-12
target=(trans(ownerPts,rig['scapula'])*S0).astype('<f4');owner=lambda U:np.array_equal((np.einsum('ij,ijk->ik',ow,U[oj])*S0).astype('<f4'),target)
assert owner(Y)
j,ww=weights(Pts,lo,n,h);co=np.einsum('ij,ij->i',ww,B[j]);sel=np.array([r['sampleIndex']for r in q['adverseRows']]);assert np.allclose(co[sel],[float(Q(r['response'][0]))for r in q['adverseRows']],atol=1e-10);point=lambda U:np.einsum('ij,ijk->ik',ww,U[j]);P0=point(Y);L0=back(P0,cl);ia,ib=tetra_edges(n);T=z['referenceRotation']
def shape(U):
 A=J(U,ia,ib,h);q=met(A);M=T.T@A;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];q['monoMin']=float(ev.min());q['monoBad']=int((ev<.012).sum());return q
def good(q):return q['badTets']==q['monoBad']==0
seed=shape(Y);assert good(seed);hist=[];best=None
with nd.Mesh(V,Fb) as M:
 def Dp(p):
  ii=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
  if len(ii):
   ds,fi,bc,fl,wi=M.query(p[ii],threads=3);d[ii]=np.maximum(-ds,0);u[ii]=(fl!=0)&(np.abs(ds)>1e-6)
  return d,u
 reserve,u0=Dp(Pts);d0,u=Dp(L0);extra0=d0-reserve
 sd,fi,bc,fl,wi=M.query(L0[sel],threads=2);assert np.all(sd<0)
 nearest=np.einsum('ij,ijk->ik',bc,V[Fb[fi]]);dirs=nearest-L0[sel];dirs=dirs/np.linalg.norm(dirs,axis=1)[:,None];assert np.all(co[sel]>0)
 # Generate a small set of deterministic outward directions and test only
 # unchanged-pin feasible material fields; no threshold manipulation.
 qrot=Rotation.from_quat(cl['q']);dirs=qrot.apply(dirs);avg=dirs.mean(0);avg/=np.linalg.norm(avg)
 dirs=np.r_[avg[None],dirs]
 for k0,v in enumerate(dirs):
  for a in [.125,.25,.5,.75,1,1.5,2,3]:
   U=Y+B[:,None]*v*a;qq=shape(U);ow0=owner(U);q0={'direction':k0,'amplitudeMm':a,'material':qq,'ownerFloat32Exact':ow0}
   if good(qq)and ow0:
    dd,u1=Dp(back(point(U),cl));ex=dd-reserve;bad=ex>.1;new=int((bad&(extra0<=.1)).sum());q0.update(adverse=int(bad.sum()),newVsWarm=new,targetAdverse=int(bad[sel].sum()),targetDepthExtraMm=ex[sel].tolist(),unresolved=int((u0|u1).sum()))
    score=(q0['targetAdverse'],new,q0['adverse'],a)
    if q0['unresolved']==0 and (best is None or score<best[0]):best=(score,U.copy(),q0)
   hist.append(q0);print(k0,a,q0.get('targetAdverse'),q0.get('newVsWarm'),q0.get('adverse'),qq['badTets'],ow0,flush=True)
 assert best is not None
 tag='middle-a105-h4-nullfit1530';np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=best[1],referenceRotation=T,pinScapula=fix,nullspaceBasis=B)
 out={'scope':__doc__,'seedTag':baseTag,'sourceOwnerNodes':len(fix),'seedMaterial':seed,'seedTargetExtraMm':extra0[sel].tolist(),'seedAdverse':int((extra0>.1).sum()),'targetSamples':sel.tolist(),'history':hist,'best':best[2],'releaseReady':False};(G/(tag+'.json')).write_text(json.dumps(out,indent=2));print('BEST',best[2],flush=True)
