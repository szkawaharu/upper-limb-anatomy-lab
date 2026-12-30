"""Source-only continuous kinematic target for the separately sliding
hypothesis. Relative geometric proximity is weighted in an energy, not
a newly asserted bone attachment. Exact remaining owners/seams; compare
unpredicted shape/contact. No clinical or release acceptance."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');I=np.flatnonzero(np.isin(labs,[7,8]));mp=np.full(len(rest),-1,int);mp[I]=np.arange(len(I));f=mp[Ffull[np.isin(labs[Ffull],[7,8]).all(1)]];x=rest[I];y=cur[I];n=len(I);pin=fix[I];free=np.flatnonzero(~pin);fi=np.flatnonzero(pin);E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);e=N(x[E[:,0]]-x[E[:,1]]);a,b=E.T;Q,ar=basis(x,f);rows=np.repeat(np.arange(len(f)*2),3);cols=np.repeat(f[:,None,:],2,axis=1).ravel();Dg=coo_matrix((Q.ravel(),(rows,cols)),shape=(2*len(f),n)).tocsr();lengths=N(x[f]-x[f[:,[1,2,0]]]);aspect=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(aspect,1));K=Dg.T@diags(np.repeat(w,2))@Dg
q=np.load(OUT/'sliding-sheet-nearest1030.npz');sel=q['d']<=2.0;i=mp[q['i'][sel]];j=mp[q['j'][sel]];d=q['d'][sel];j0=q['j'][sel];internal=j>=0;ext=~internal;rows=np.r_[np.arange(len(i)),np.arange(len(i))[internal]];cols=np.r_[i,j[internal]];vals=np.r_[np.ones(len(i)),-np.ones(internal.sum())];M=coo_matrix((vals,(rows,cols)),shape=(len(i),n)).tocsr();external=np.zeros((len(i),3));external[ext]=(cur-rest)[j0[ext]]
rig=json.load(open('../results/rig-stock86-87.json'))['87']['humerus'];rot=Rotation.from_quat(rig['q']);p=np.array(rig['p'])/S;r=np.array(rig['rest'])/S;Hmotion=rot.apply(x-r)+p-x
# Rigid-humerus-only target for sheet8 is identifiable and shape exact,
# but is not anatomically sufficient. Preserve true owner endpoints.
qrows=[]
def audit(v,name):
 assert np.array_equal(v[fix],raw[fix]);sh=[]
 for part in [7,8]:
  g=Ffull[(labs[Ffull]==part).all(1)];Q,ar=basis(rest,g);ctr=rest[np.unique(g)].mean(0);m0,s0=measures(rest,rest,g,Q,ar,ctr);m1,s1=measures(rest,v.astype(float)/S,g,Q,ar,ctr);m1.update({'part':part,'volumeRatio':m1['volume']/m0['volume']});sh.append(m1)
 ids=np.flatnonzero(np.any(v!=orig,1));p=OUT/f'sliding-harmonic-{name}1030.npz';np.savez_compressed(p,index=ids.astype('<u4'),position=v[ids],latCount=nlat);gap=N(v[q['i'][sel]].astype(float)/S-v[j0].astype(float)/S);row={'name':name,'shapeRows':sh,'relativeMedian':float(np.median(gap)),'relativeOver5Extra':int(((gap-d)>5).sum()),'sha':H(p.read_bytes()),'maxMoveAmbiguousMm':float(N(v[ambiguous].astype(float)/S-cur[ambiguous]).max())};qrows.append(row);print(row,flush=True)
# Pure humeral rigid motion of sheet8, keep part7 fixed. Oracle not candidate.
v=raw.copy();ii=np.flatnonzero(labs==8);v[ii]=(rot.apply(rest[ii]-r)*S+np.asarray(rig['p'])).astype('<f4');v[fix]=raw[fix];audit(v,'humerus8')
for strength in [.05,.25,1.]:
 ew=strength*np.clip((2.25-d)/1.75,.1,1);A=K+M.T@diags(ew)@M;lu=splu(A[free][:,free].tocsc());u=y-x;u[free]=lu.solve((M.T@(ew[:,None]*external))[free]-A[free][:,fi]@u[fi]);v=raw.copy();v[I]=((x+u)*S).astype('<f4');v[fix]=raw[fix];audit(v,f'coupled-{strength:g}')
(OUT/'sliding-harmonic-target1030.json').write_text(json.dumps({'scope':__doc__,'rows':qrows,'releaseReady':False},indent=2))
