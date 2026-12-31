"""Construct a midpoint field from two independently verified static
research endpoints. Actual measured bone rig enforces true owner support
exactly; harmonic correction minimizes added variation. Not a continuous
path, contact, physical or release proof."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid0030');S=.00555;H=lambda a:hashlib.sha256(a).hexdigest();aTag='direct-broad-normal0000';bTag='direct-neighbor-postant-guard0000';a=np.load(D/(aTag+'.npz'));b=np.load(D/(bTag+'.npz'));assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus','posteriorFrozenNodes'])
n=a['n'];h=float(a['step']);N=len(a['field']);C=np.indices(tuple(n)).reshape(3,-1).T;X=C*h+a['lo'];pinS=a['pinScapula'];pinH=a['pinHumerus'];pins=np.union1d(pinS,pinH);assert len(pins)==len(pinS)+len(pinH)
sr=json.load(open('/tmp/stock-midpoint0030/receipt.json'));assert sr['allPassed'];rig={q['angle']:q['meta']['bones']for q in sr['poses']}
def tx(k,v,angle):
 q=rig[angle][k];return Rotation.from_quat(q['q']).apply(v-np.array(q['rest'])/S)+np.array(q['p'])/S
for k,ix in [('scapula',pinS),('humerus',pinH)]:
 for z,angle in [(a,135),(b,134.5)]:assert np.max(abs(z['field'][ix]-tx(k,X[ix],angle)))<1e-10
desired=np.empty_like(a['field']);desired[pinS]=tx('scapula',X[pinS],134.75);desired[pinH]=tx('humerus',X[pinH],134.75)
free=np.setdiff1d(np.arange(N),pins);idx=np.arange(N).reshape(tuple(n));ee=[]
for ax in range(3):
 l=[slice(None)]*3;r=l.copy();l[ax]=slice(None,-1);r[ax]=slice(1,None);ee.append(np.c_[idx[tuple(l)].ravel(),idx[tuple(r)].ravel()])
i,j=np.concatenate(ee).T;adj=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(N,N)).tocsr();L=diags(np.asarray(adj.sum(1)).ravel())-adj;fac=splu(L[free][:,free].tocsc())
Y=.5*(a['field']+b['field']);T=.5*(a['referenceRotation']+b['referenceRotation']);corr=np.zeros_like(Y);corr[pins]=desired[pins]-Y[pins];corr[free]=fac.solve(-L[free][:,pins]@corr[pins]);U=Y+corr;U[pins]=desired[pins];assert np.array_equal(U[pins],desired[pins])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
rows=[]
for mode,Q in [('straight',Y),('owner-harmonic',U)]:
 Jm=J(Q,ia,ib,h);m=met(Jm);M=T.T@Jm;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];m.update(monoBad=int((ev<.005).sum()),monoMin=float(ev.min()));rows.append(dict(mode=mode,metrics=m,ownerMaxErrorMm=float(np.linalg.norm(Q[pins]-desired[pins],axis=1).max())));print(rows[-1],flush=True)
d={k:a[k]for k in a.files};d.update(field=U,referenceRotation=T,locallyReleasedPosteriorNodes=np.union1d(a['locallyReleasedPosteriorNodes'],b['locallyReleasedPosteriorNodes']));tag='midpoint134p75-harmonic0030';np.savez_compressed(D/(tag+'.npz'),**d)
out=dict(scope=__doc__,base135=aTag,base134p5=bTag,measuredAngle=134.75,ownerNodes=len(pins),maxHarmonicCorrectionMm=float(np.linalg.norm(corr,axis=1).max()),maxMidpointOwnerErrorBeforeMm=rows[0]['ownerMaxErrorMm'],ownerExact=True,fileSHA=H((D/(tag+'.npz')).read_bytes()),rows=rows,releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(out,indent=2));print(out)
