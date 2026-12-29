"""Research only: audit shared raw pectoralis-union boundary points against
the actual posed source-parent triangles. A single continuous material field
does not imply equality of independently linearly rendered source triangles."""
from pathlib import Path as P
import numpy as np,json,hashlib,itertools
O=P('test-results/v077-pec-raw-seam-consistency1430');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('raw');U=folder('union');qf=U/'raw-principal-union.npz';assert H(qf.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';u=np.load(qf);v0=u['positionsMm'];faces0=u['faces'];region=u['region'];parent=u['originalFace']
V,vm=np.unique(v0,axis=0,return_inverse=True);F=vm[faces0];assert np.array_equal(V[F],v0[faces0])
names=['v60PecStern','v60PecAbd','v60PecClav'];data=[];positions={}
def volume(V,F):
 x=V-V.mean(0);return np.einsum('ij,ij->i',x[F[:,0]],np.cross(x[F[:,1]],x[F[:,2]])).sum()/6
for i,name in enumerate(names):
 q=np.load(A/name/'source-raw-and-lift.npz')
 if name=='v60PecAbd':idx=np.arange(len(q['positionsMm']))
 else:idx=np.load(next(P('/tmp/'+('stern'if name=='v60PecStern'else'clav')).rglob('quality-exact-tets.npz')))['rawMajorIndices']
 R=q['positionsMm'][idx];mp=np.full(len(q['positionsMm']),-1,int);mp[idx]=np.arange(len(idx));G=mp[q['faces'][np.isin(q['faces'],idx).all(1)]]
 if volume(R,G)<0:G=G[:,[0,2,1]]
 assert (G>=0).all()
 data.append({'V':R,'F':G,'idx':idx,'rawFaces':q['faces'],'pin':(q['rawFixed0']|q['rawFixed1'])[idx],'rawPos':q['positionsMm'],'stock':q['diagnosticLiftMm'][idx]})
 fields={'neutral':R,'stock':q['diagnosticLiftMm'][idx]}
 for tag,runname in [('threeSurface','three'),('shapeBias','bias')]:
  D=folder(runname);rec=next(x for x in json.load(open(D/'receipt.json'))['rows'][0]['sets']if x['id']==name and x['raw']);f=D/rec['file'];assert H(f.read_bytes())==rec['sha256'];p=np.load(f);assert np.array_equal(p['faces'],q['faces']);fields[tag]=p['positionsMm'][idx]
 D=folder('wide');rec=next(x for x in json.load(open(D/'receipt.json'))['rows']if x['radiusMm']==20.0);f=D/f'blend20-raw-{name}.npz';sha=next(x['sha256']for x in rec['files']if x['name']==f.name);assert H(f.read_bytes())==sha;p=np.load(f);assert np.array_equal(p['faces'],q['faces']);fields['protect20']=p['positionsMm'][idx]
 positions[i]=fields
# One witness per union vertex per unique parent region+face. Parent mapping is
# source-labelled, not closest face guess; barycentric points reconstructed from
# exact same raw unmodified mesh.
vid=F.reshape(-1);rg=np.repeat(region,3);pa=np.repeat(parent,3);keys=np.unique(np.stack([vid,rg,pa],axis=1),axis=0)
bc=np.zeros((len(keys),3));err=np.zeros(len(keys));pinAll=np.zeros(len(keys),bool)
for i,d in enumerate(data):
 ii=np.flatnonzero(keys[:,1]==i);p=d['V'][d['F'][keys[ii,2]]];a=p[:,1]-p[:,0];b=p[:,2]-p[:,0];n=np.cross(a,b);nl=np.linalg.norm(n,axis=1);diff=V[keys[ii,0]]-p[:,0];den=nl**2;u=np.einsum('ij,ij->i',np.cross(diff,b),n)/den;w=np.einsum('ij,ij->i',np.cross(a,diff),n)/den;bc[ii]=np.stack([1-u-w,u,w],axis=1);err[ii]=abs(np.einsum('ij,ij->i',diff,n))/nl;pinAll[ii]=d['pin'][d['F'][keys[ii,2]]].all(1)
assert err.max()<1e-8 and bc.min()>-1e-8
print('RAW_SEAM_SOURCE',json.dumps({'vertices':len(V),'sourceWitnessParents':len(keys),'maxParentPlaneMm':float(err.max()),'minBarycentric':float(bc.min()),'originalExactFaceCoordinates':True,'fixedParentWitness':int(pinAll.sum())}),flush=True)
off=np.r_[0,np.cumsum(np.bincount(keys[:,0],minlength=len(V)))];mult=np.flatnonzero(np.diff(off)>1)
pairs=[];same=[]
for i in mult:
 z=np.arange(off[i],off[i+1])
 for a,b in itertools.combinations(z,2):
  (pairs if keys[a,1]!=keys[b,1] else same).append((a,b))
pairs=np.asarray(pairs,int);same=np.asarray(same,int);crossVertices=np.unique(keys[pairs[:,0],0]);print('RAW_SEAM_PAIRS',json.dumps({'crossParentPairs':len(pairs),'crossVertices':len(crossVertices),'sameRegionPairs':len(same)}),flush=True)
def stats(d,ids):
 return {'count':len(d),'maxMm':float(d.max())if len(d)else 0.,'p50Mm':float(np.quantile(d,.5))if len(d)else 0.,'p95Mm':float(np.quantile(d,.95))if len(d)else 0.,'above':{str(t):int((d>t).sum())for t in [.001,.05,.1,.5,1.,2.]},'maxSourceVertex':int(ids[np.argmax(d)])if len(d)else None}
rows=[]
for mode in ['neutral','stock','threeSurface','protect20','shapeBias']:
 P=np.zeros((len(keys),3))
 for i,d in enumerate(data):
  ii=np.flatnonzero(keys[:,1]==i);P[ii]=np.einsum('ij,ijk->ik',bc[ii],positions[i][mode][d['F'][keys[ii,2]]])
 if mode=='neutral':assert np.max(np.linalg.norm(P-V[keys[:,0]],axis=1))<1e-8
 gap=np.linalg.norm(P[pairs[:,0]]-P[pairs[:,1]],axis=1);sg=np.linalg.norm(P[same[:,0]]-P[same[:,1]],axis=1)
 maxPer=np.zeros(len(V));np.maximum.at(maxPer,keys[pairs[:,0],0],gap)
 pairStats=[]
 for a,b in [(0,1),(0,2),(1,2)]:
  mask=(np.minimum(keys[pairs[:,0],1],keys[pairs[:,1],1])==a)&(np.maximum(keys[pairs[:,0],1],keys[pairs[:,1],1])==b);pairStats.append({'regions':[names[a],names[b]],**stats(gap[mask],keys[pairs[mask,0],0])})
 worst=np.argsort(maxPer)[-20:][::-1];details=[]
 for j in worst:
  if maxPer[j]<=1e-10:continue
  idx=np.arange(off[j],off[j+1]);details.append({'sourceVertex':int(j),'sourceCoordMm':V[j].tolist(),'gapMm':float(maxPer[j]),'parents':[{'region':names[keys[k,1]],'face':int(keys[k,2]),'fixedParent':bool(pinAll[k]),'predictionMm':P[k].tolist()}for k in idx]})
 fixedmask=pinAll[pairs[:,0]]&pinAll[pairs[:,1]]
 res={'mode':mode,'crossVertex':stats(maxPer[crossVertices],crossVertices),'crossParentPairs':stats(gap,keys[pairs[:,0],0]),'sameRegionPairs':stats(sg,keys[same[:,0],0]),'crossFixedParents':stats(gap[fixedmask],keys[pairs[fixedmask,0],0]),'pairStats':pairStats,'worst':details};rows.append(res)
 print('RAW_SEAM_RESULT',json.dumps({k:v for k,v in res.items()if k!='worst'}),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
