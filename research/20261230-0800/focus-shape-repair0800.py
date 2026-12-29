"""Local shape-band and per-component global-volume correction of
coupled native lat–serratus trial. No new attachments or seam shift.
Exact self/bone/other muscle checks required independently."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');D=Path('../../work0800/results');OLD=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());q=np.load(OLD/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Q=q['positionsF32'];G=q['faces'].astype(int);C=q['classes'];nlat=len(X);xx=np.r_[X,Y];orig=np.r_[L,Q];F0=np.r_[F,G+nlat];fixed=np.asarray(sorted(set(fixed)|set((np.flatnonzero(C!=0)+nlat).tolist())),int);anatomicalFixed=fixed.copy();fixed=np.unique(np.r_[fixed,np.load(D/'focus-risks0800.npz')['risk']])
E=np.unique(np.sort(F0[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);LL=N(xx[E[:,1]]-xx[E[:,0]]);AR=N(np.cross(xx[F0[:,1]]-xx[F0[:,0]],xx[F0[:,2]]-xx[F0[:,0]]))
com=[]
for k in [0,7,8,9]:com.append((str(k),F[(labels[F]==k).all(1)]))
com.append(('serratus',G+nlat));refs={}
for k,f in com:
 ctr=xx[np.unique(f)].mean(0);a=xx[f]-ctr;rv=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6);refs[k]=(ctr,rv)
def metric(v):
 v=v.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/LL;ar=N(np.cross(v[F0[:,1]]-v[F0[:,0]],v[F0[:,2]]-v[F0[:,0]]))/AR;vol={}
 for k,f in com:
  ctr,rv=refs[k];a=v[f]-ctr;vol[k]=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6/rv)
 return er,ar,vol
bad=lambda a:(a<.5)|(a>2)
out={'scope':__doc__,'rows':[],'releaseReady':False}
for filename in sys.argv[1:]:
 p=D/filename;z=np.load(p);raw=orig.copy();raw[z['index']]=z['position'];e,a,vol=metric(raw);base=raw.astype(float)/S;seed=set(E[bad(e)].ravel())|set(F0[bad(a)].ravel())
 for _ in range(3):seed.update(E[np.isin(E,list(seed)).any(1)].ravel())
 ix=np.asarray(sorted(seed-set(fixed.tolist())),int);mv=np.full(len(xx),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F0,ix).any(1));ee=E[ei];ff=F0[fi];Le=LL[ei];Ae=AR[fi];nd=3*len(ix);print(filename,'bad',int(bad(e).sum()),int(bad(a).sum()),'support',len(ix),flush=True)
 # Exact volume change of affected triangles, rest is identical.
 vols=[]
 for k,f in com:
  af=f[np.isin(f,ix).any(1)];ctr,rv=refs[k];v0=base[af]-ctr;part0=float(np.einsum('ij,ij->i',v0[:,0],np.cross(v0[:,1],v0[:,2])).sum()/6);vols.append((k,af,ctr,rv,part0))
 def calc(d):
  v=base.copy();v[ix]+=d.reshape(-1,3);u=v[ee[:,1]]-v[ee[:,0]];ln=N(u);er=ln/Le;a,b,c=v[ff].transpose(1,0,2);ab=b-a;ac=c-a;cr=np.cross(ab,ac);ar=N(cr)/Ae;return v,u,ln,er,ab,ac,cr,ar
 W=150.
 def fn(d):
  v,_,_,er,_,_,_,ar=calc(d);vr=[]
  for k,f,ctr,rv,part0 in vols:
   a=v[f]-ctr;ds=float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6-part0)/rv;vr.append(ds*W)
  return np.r_[np.minimum(er-.5015,0)+np.maximum(er-1.9985,0),np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0),vr,d*.001]
 def jac(d):
  v,u,ln,er,ab,ac,cr,ar=calc(d);ge=u/np.maximum(ln[:,None],1e-24)/Le[:,None];ge*=((er<.5015)|(er>1.9985))[:,None];n=cr/np.maximum(N(cr)[:,None],1e-24);gb=np.cross(ac,n)/Ae[:,None];gc=np.cross(n,ab)/Ae[:,None];ga=-gb-gc;ms=((ar<.5015)|(ar>1.9985))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for j in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+j).tolist());vs.extend(g[ok,j].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for j,g in enumerate([ga*ms,gb*ms,gc*ms]):app(ff[:,j],g,len(ee))
  off=len(ee)+len(ff)
  for k,f,ctr,rv,part0 in vols:
   if len(f):
    a=v[f]-ctr;g0=np.zeros((len(ix),3));g=[np.cross(a[:,1],a[:,2]),np.cross(a[:,2],a[:,0]),np.cross(a[:,0],a[:,1])]
    for j in range(3):
     sel=mv[f[:,j]]>=0;np.add.at(g0,mv[f[sel,j]],g[j][sel]/(6*rv)*W)
    nz=np.flatnonzero(g0.ravel());rs.extend([off]*len(nz));cs.extend(nz.tolist());vs.extend(g0.ravel()[nz].tolist())
   off+=1
  rs.extend(range(off,off+nd));cs.extend(range(nd));vs.extend([.001]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(off+nd,nd))
 prev=np.zeros(nd)
 for lim in [.15,.35,.6]:
  opt=least_squares(fn,np.clip(prev,-lim,lim),jac=jac,bounds=(-lim,lim),max_nfev=130,ftol=1e-9,gtol=1e-9,xtol=1e-9);prev=opt.x;v=raw.copy();v[ix]=((base[ix]+prev.reshape(-1,3))*S).astype('<f4');assert np.array_equal(v[anatomicalFixed],orig[anatomicalFixed])and np.array_equal(v[fixed],raw[fixed]);ee0,aa0,vo=metric(v);row={'file':filename,'trustMm':lim,'support':len(ix),'edgeBad':int(bad(ee0).sum()),'faceBad':int(bad(aa0).sum()),'volumes':vo,'maxLocalMoveMm':float(N((v[ix].astype(float)-raw[ix])/S).max())};print(row,flush=True)
  if row['edgeBad']==row['faceBad']==0 and all(.95<=v<=1.05 for v in vo.values()):break
 I=np.flatnonzero((v!=orig).any(1));f=D/('repaired-'+filename);np.savez_compressed(f,index=I.astype('<u4'),position=v[I],latCount=nlat);row.update({'candidateFile':f.name,'candidateSHA':H(f.read_bytes()),'badEdges':np.flatnonzero(bad(ee0)).tolist(),'badFaces':np.flatnonzero(bad(aa0)).tolist()});out['rows'].append(row);(D/'focus-shape-repair0800.json').write_text(json.dumps(out,indent=2))
