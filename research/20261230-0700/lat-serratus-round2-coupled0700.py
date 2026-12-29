"""Reciprocal native lat/serratus source-facing exits at 87°, sparse coupled
surface displacement with smooth edge regularization, bone-near guards,
hard preserved source pins/coincident seams and first-order per-sheet
global volume equality. Numeric candidate generation, not release."""
from pathlib import Path
import numpy as np,json,hashlib,re
from scipy.sparse import coo_matrix,vstack,diags,eye
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import cg
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());q=np.load(D/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Q=q['positionsF32'].astype(float)/S;G=q['faces'].astype(int);C=q['classes'];nlat=len(X);Nall=nlat+len(Y);xx=np.r_[X,Y];yy=np.r_[L,Q];ff=np.r_[F,G+nlat];fixed=np.asarray(sorted(set(fixed)|set((np.flatnonzero(C!=0)+nlat).tolist())),int)
origRaw=(yy*S).astype('<f4');patch=np.load(D/'repaired-native-coupled-l90-a0.750700.npz');v0=origRaw.copy();v0[patch['index']]=patch['position'];yy=v0.astype(float)/S;assert np.array_equal(v0[fixed],origRaw[fixed]);ex=np.load(D/'native-pair-repaired-exits0700.npz')
# All source-relative inside-to-outside constraints in both directions.
ids=[];target=[];origin=[];coef=[];dr=[];weight=[];tags=[]
for k in [0,7,8,9]:
 for tag,aoff,boff in [(f'lat{k}',0,nlat),(f'serr{k}',nlat,0)]:
  i=ex[tag+'-ids']+aoff;f=ex[tag+'-faces']+boff;b=ex[tag+'-bary'];d=ex[tag+'-dirs'];dist=ex[tag+'-dist'];j=np.c_[i,f];g=np.concatenate([d[:,None,:],-b[:,:,None]*d[:,None,:]],axis=1);ids.append(j);dr.append(g);target.append(np.clip(dist,.0,3.));weight.extend(np.full(len(i),3.));tags.extend([tag]*len(i));print(tag,len(i),flush=True)
ids=np.concatenate(ids);dr=np.concatenate(dr);target=np.concatenate(target);weight=np.asarray(weight)
edge=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(xx[edge[:,1]]-xx[edge[:,0]]);Ae=N(np.cross(xx[ff[:,1]]-xx[ff[:,0]],xx[ff[:,2]]-xx[ff[:,0]]));ea,eb=edge.T;graph=coo_matrix((np.r_[Le,Le],(np.r_[ea,eb],np.r_[eb,ea])),shape=(Nall,Nall)).tocsr();seed=np.unique(ids);distance=dijkstra(graph,indices=seed,min_only=True,directed=False);active=np.flatnonzero((distance<=14)&~np.isin(np.arange(Nall),fixed));mv=np.full(Nall,-1,int);mv[active]=np.arange(len(active));nd=3*len(active);print('active',len(active),'constraints',len(ids),flush=True)
def mat(ids,grad):
 rr=[];cc=[];vv=[];nr=len(ids)
 for j in range(ids.shape[1]):
  v=mv[ids[:,j]];ok=np.flatnonzero(v>=0);rr.extend(np.repeat(ok,3));cc.extend((v[ok,None]*3+np.arange(3)).ravel());vv.extend(grad[ok,j].ravel())
 return coo_matrix((vv,(rr,cc)),shape=(nr,nd)).tocsr()
# Normalize repeated vertex samples/triangles, retaining both source directions.
Cmat=mat(ids,dr);M=[diags(weight)@Cmat];rhs=[target*weight]
# Tangential coupling weakly prevents large changes to original relative position.
# source barycentric coefficients extracted from nonzero axis projection.
bar=np.zeros((len(ids),3));bar=-np.einsum('nki,ni->nk',dr[:,1:],dr[:,0]);forw=dr[:,0]
for ax in np.eye(3):
 d=np.broadcast_to(ax,(len(ids),3));g=np.concatenate([d[:,None,:],-bar[:,:,None]*d[:,None,:]],axis=1);M.append(mat(ids,g)*.15);rhs.append(np.zeros(len(ids)))
# Bone near protection: verify immutable source identities using archive receipt.
AT=Path('/tmp/atlas0530');s=S;atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open(D/'rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};boneRows=0
for name,file in bones.items():
 raw=(AT/file).read_bytes();rec=ids0[file[:-4]];assert H(raw)==rec['sha256'];num=int(np.frombuffer(raw,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(raw,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);rr=rig.get(name,identity);rot=Rotation.from_quat(rr['q']);pos=np.array(rr['p'])/S;rest=np.array(rr['rest'])/S;Qb=rot.inv().apply(yy[active]-pos)+rest;sel=np.flatnonzero(((Qb>=lo-1.5)&(Qb<=hi+1.5)).all(1))
 if not len(sel):continue
 b=Bone(file,identity);ds=b.signed(Qb[sel],False,2.5);ok=(ds<2.5)&(ds>-3.);sel=sel[ok]
 if not len(sel):continue
 g=b.grad(Qb[sel]);g=rot.apply(g);gi=active[sel]
 # soft normal displacement preservation near real bone, not artificial pin.
 M.append(mat(gi[:,None],g[:,None,:])*7.);rhs.append(np.zeros(len(gi)));boneRows+=len(gi)
print('boneRows',boneRows,flush=True)
M=vstack(M).tocsr();rhs=np.concatenate(rhs);CC=M.T@M;rr=M.T@rhs
# graph displacement-gradient penalty
ee=edge[np.isin(edge,active).any(1)];Le0=N(xx[ee[:,1]]-xx[ee[:,0]]);a=mv[ee[:,0]];b=mv[ee[:,1]];rows=[];cols=[];vals=[]
for v,sgn in [(a,-1),(b,1)]:
 ok=np.flatnonzero(v>=0);rows.extend((3*ok[:,None]+np.arange(3)).ravel());cols.extend((3*v[ok,None]+np.arange(3)).ravel());vals.extend(np.repeat(sgn/np.sqrt(np.maximum(Le0[ok],.25)),3))
Lmat=coo_matrix((vals,(rows,cols)),shape=(3*len(ee),nd)).tocsr();DD=Lmat.T@Lmat
# global signed volume for each closed native material sheet + serratus
components=[]
for k in [0,7,8,9]:components.append((str(k),F[(labels[F]==k).all(1)]))
components.append(('serratus',G+nlat));GR=[];refvol={}
for k,f in components:
 cc=xx[np.unique(f)].mean(0);a=xx[f]-cc;refvol[k]=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6);v=yy[f]-cc;vg=np.zeros_like(yy)
 for j in range(3):np.add.at(vg,f[:,j],np.cross(v[:,(j+1)%3],v[:,(j+2)%3])/6)
 g=vg[active].ravel();ln=N(g);assert ln>0;GR.append(g/ln)
GR=np.stack(GR)
def metric(v):
 e=N(v[edge[:,1]]-v[edge[:,0]])/Le;a=N(np.cross(v[ff[:,1]]-v[ff[:,0]],v[ff[:,2]]-v[ff[:,0]]))/Ae;vo={}
 for k,f in components:
  cc=xx[np.unique(f)].mean(0);z=v[f]-cc;vo[k]=float(np.einsum('ij,ij->i',z[:,0],np.cross(z[:,1],z[:,2])).sum()/6/refvol[k])
 eb=(e<.5)|(e>2);ab=(a<.5)|(a>2);return {'edgeBad':int(eb.sum()),'faceBad':int(ab.sum()),'volumes':vo,'latEdgeBad':int((eb&(edge[:,0]<nlat)).sum()),'latFaceBad':int(ab[:len(F)].sum()),'serrEdgeBad':int((eb&(edge[:,0]>=nlat)).sum()),'serrFaceBad':int(ab[len(F):].sum())}
base=metric(yy);print('base',base,flush=True);res={'scope':__doc__,'base':base,'active':len(active),'boneRows':boneRows,'constraints':len(ids),'matrix':list(M.shape),'trials':[],'releaseReady':False}
for lam in [90.,180.]:
 A=CC+lam*DD+eye(nd,format='csr')*.04;pc=diags(1/np.maximum(A.diagonal(),1e-10));HH=[];infos=[]
 for g in GR:
  h,info=cg(A,g,M=pc,rtol=1e-7,maxiter=1400);HH.append(h);infos.append(int(info))
 Hm=np.stack(HH,1);sol,info=cg(A,rr,M=pc,rtol=1e-6,maxiter=1400);sol=sol-Hm@np.linalg.solve(GR@Hm,GR@sol);vv=sol.reshape(-1,3);print('CG',lam,info,infos,float(N(GR@sol)),float(N(vv).max()),flush=True)
 for amp in [.5,.75,1.]:
  mat0=yy.copy();mat0[active]+=amp*vv;raw=(mat0*S).astype('<f4');assert np.array_equal(raw[fixed],(yy[fixed]*S).astype('<f4'));v=raw.astype(float)/S;out=metric(v);proj=np.maximum(target-Cmat@(amp*sol),0);out.update({'lambda':lam,'amp':amp,'projectedMeanMm':float(proj.mean()),'projectedNearZero':int((proj<.01).sum()),'projectedBaselineMeanMm':float(target.mean()),'maxMoveMm':float(N(v-yy).max())});i=np.flatnonzero((raw!=origRaw).any(1));p=D/f'native-round2-l{lam:g}-a{amp:g}0700.npz';np.savez_compressed(p,index=i.astype('<u4'),position=raw[i],latCount=nlat);out.update({'file':p.name,'sha':H(p.read_bytes())});res['trials'].append(out);print(out,flush=True);(D/'native-round2-ls0700.json').write_text(json.dumps(res,indent=2))
