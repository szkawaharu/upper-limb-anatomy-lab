"""Piecewise interpolation of independently checked common fields with
actual measured bone affine owner residual from reusable harmonic basis.
All intermediate candidate gates remain independent; no dynamic contact
or all-direction release claims."""
from pathlib import Path
import numpy as np,json,hashlib,sys,itertools
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();anchorTags={134.5:'direct-neighbor-postant-guard0000',134.75:'midpoint-group-opt0030',135.:'direct-broad-normal0000'};anc={x:np.load(D/(t+'.npz'))for x,t in anchorTags.items()};a=anc[134.5];n=a['n'];h=float(a['step']);N=len(a['field']);I=np.indices(tuple(n)).reshape(3,-1).T;X=I*h+a['lo'];c=X.mean(0);scale=np.maximum(np.ptp(X,axis=0)/2,1)
for b in anc.values():assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus','posteriorFrozenNodes'])
pin=[a['pinScapula'],a['pinHumerus']];pins=np.union1d(*pin);free=np.setdiff1d(np.arange(N),pins);B=np.zeros((N,8))
for g,ix in enumerate(pin):B[ix,4*g:4*g+4]=np.c_[np.ones(len(ix)),(X[ix]-c)/scale]
idx=np.arange(N).reshape(tuple(n));edges=[]
for s in range(3):
 l=[slice(None)]*3;r=l.copy();l[s]=slice(None,-1);r[s]=slice(1,None);edges.append(np.c_[idx[tuple(l)].ravel(),idx[tuple(r)].ravel()])
i,j=np.concatenate(edges).T;A=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(N,N)).tocsr();L=diags(np.asarray(A.sum(1)).ravel())-A;fac=splu(L[free][:,free].tocsc());B[free]=fac.solve(-L[free][:,pins]@B[pins]);assert np.max(np.abs((L@B)[free]))<1e-10
sr=json.load(open('/tmp/stock-grid0030/receipt.json'));assert sr['allPassed'];rig={p['angle']:p['meta']['bones']for p in sr['poses']}
def aff(q):
 R=Rotation.from_quat(q['q']).as_matrix();t=np.array(q['p'])/S-R@np.array(q['rest'])/S;return R,t
def compose(angle,aa,bb):
 t=(angle-aa)/(bb-aa);u,v=anc[aa],anc[bb];Y=(1-t)*u['field']+t*v['field'];coef=[];T=(1-t)*u['referenceRotation']+t*v['referenceRotation'];pos={}
 for k,ix in zip(['scapula','humerus'],pin):
  R0,p0=aff(rig[aa][k]);R1,p1=aff(rig[bb][k]);Ra,pa=aff(rig[angle][k]);dr=Ra-(1-t)*R0-t*R1;dt=pa-(1-t)*p0-t*p1;coef.append(np.vstack([dr@c+dt,(dr*scale[None,:]).T]))
  q=rig[angle][k];pos[k]=Rotation.from_quat(q['q']).apply(X[ix]-np.array(q['rest'])/S)+np.array(q['p'])/S
 V=Y+B@np.vstack(coef)
 for k,ix in zip(['scapula','humerus'],pin):V[ix]=pos[k]
 d={k:u[k]for k in u.files};d.update(field=V,referenceRotation=T,locallyReleasedPosteriorNodes=np.union1d(u['locallyReleasedPosteriorNodes'],v['locallyReleasedPosteriorNodes']))
 return d,t,float(np.linalg.norm(V-Y,axis=1).max())
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
angles=[float(x)for x in sys.argv[1:]]or [q for q in sorted(rig)if q not in anc];rows=[]
for angle in angles:
 assert angle in rig and angle not in anc
 aa,bb=(134.5,134.75)if angle<134.75 else (134.75,135.);d,t,shift=compose(angle,aa,bb);tag='sample-'+str(angle).replace('.','p')+'-0030';Jm=J(d['field'],ia,ib,h);m=met(Jm);M=d['referenceRotation'].T@Jm;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];m.update(monoBad=int((ev<.005).sum()),monoMin=float(ev.min()));np.savez_compressed(D/(tag+'.npz'),**d)
 row=dict(angle=angle,tag=tag,segment=[aa,bb],t=t,metrics=m,ownerExact=True,maxOwnerHarmonicMm=shift,fileSHA=H((D/(tag+'.npz')).read_bytes()),releaseReady=False);rows.append(row);print(row,flush=True)
(G/'sample-owner-fields0030.json').write_text(json.dumps(dict(scope=__doc__,anchors=anchorTags,rows=rows,releaseReady=False),indent=2))
