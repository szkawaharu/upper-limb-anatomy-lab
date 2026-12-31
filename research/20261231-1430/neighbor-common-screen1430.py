"""Compare unchanged original owner constraints for one common material
map of upper trapezius and four source-exact neighboring muscles. Strong
owner-cell locks are only a sufficient design, not fundamental pin
incompatibility. Pairwise upper-stretch >2 is a necessary impossibility
witness for globally 2-Lipschitz convex ambient chart. No new attachment."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,itertools,importlib.util
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from fractions import Fraction
D=Path('../grid1400');P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
spec=importlib.util.spec_from_file_location('tr','research/20261231-1400/trap-grid-screen1400.py');t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t);g=t.g
raw=json.load(open(P/'receipt.json'));stock=json.load(open(R/'receipt.json'));prior=json.load(open('research/20261231-0830/source-topology0830.json'))
sources={'v59TrapUpper':{'V':t.X,'F':t.F,'rawWorld':t.X*S,'owner':t.C,'worldSHA':t.r['sourceRestSHA']}};fixed={k:[]for k in ['trunk','clavicle','scapula']};names={k:[]for k in fixed}
def group(k,V,ids,label):
 fixed[k].append(V[ids]);names[k].extend((label,int(i))for i in ids)
group('trunk',t.X,np.flatnonzero(t.C==1),'v59TrapUpper/raw')
group('clavicle',t.X,np.flatnonzero(t.C==2),'v59TrapUpper/raw')
rows=[]
for rec in raw['rows']:
 k=rec['id'];old=next(x for x in prior['rows']if x['id']==k);assert all(rec[p]==old[p]for p in ('rawFaces','exactFaces','exactVertices','omittedPairs','materialOK','sourceExact'))
 sr=next(x for x in stock['source']if x['id']==k)
 def read(p,d,q=None):
  b=p.read_bytes()
  if q:assert H(b)==q
  return np.frombuffer(b,d)
 c=read(R/'reference'/sr['files']['rest']['name'],'<f4',sr['files']['rest']['sha']).reshape(-1,3).astype(float)/S
 w=read(R/'reference'/sr['files']['weights']['name'],'<f4',sr['files']['weights']['sha'])
 x=read(P/f'{k}-rest64.bin','<f8').reshape(-1,3);v=x/S;f=read(P/f'{k}-faces.bin','<u4').reshape(-1,3);p=read(P/f'{k}-parent.bin','<u4');assert len(v)==len(p) and p.max()<len(w)
 owner=np.where(w[p]==0,1,np.where(w[p]==1,3,0))
 group('trunk',v,np.flatnonzero(owner==1),k+'/raw');group('scapula',v,np.flatnonzero(owner==3),k+'/raw')
 group('trunk',c,np.flatnonzero(w==0),k+'/coarse');group('scapula',c,np.flatnonzero(w==1),k+'/coarse')
 sources[k]={'V':v,'F':f,'rawWorld':x,'owner':owner,'worldSHA':H(x.tobytes())}
 rows.append({'id':k,'sourceWorldSHA':H(x.tobytes()),'facesSHA':H(f.tobytes()),'parentSHA':H(p.tobytes()),'weightsSHA':sr['files']['weights']['sha'],'rawOwnersTrunk':int((owner==1).sum()),'rawOwnersScapula':int((owner==3).sum()),'virtualCoarseTrunk':int((w==0).sum()),'virtualCoarseScapula':int((w==1).sum()),'sourceEdgeFour':rec['sourceEdgeFour'],'zeroSheetPairs':rec['omittedPairs']})
for k in fixed:fixed[k]=np.concatenate(fixed[k]);assert len(fixed[k])==len(names[k])
allV=np.concatenate([x['V'] for x in sources.values()]);rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))
def tx(k,V,rig):
 if k=='trunk':return V.copy()
 q=rig[k];return Rotation.from_quat(q['q']).apply(V-np.array(q['rest'])/S)+np.array(q['p'])/S
pinpairs=[]
for a in [0,30,60,90,135,171]:
 rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==a)
 for ka,kb in itertools.combinations(fixed,2):
  A=fixed[ka];B=fixed[kb];Q=tx(ka,A,rig);T=tx(kb,B,rig);worst=(-1,None);below=above=zero=0
  for st in range(0,len(A),256):
   d0=cdist(A[st:st+256],B,'sqeuclidean');d1=cdist(Q[st:st+256],T,'sqeuclidean')
   zero+=int(((d0==0)&(d1>0)).sum());above+=int((d1>4*d0).sum());below+=int((4*d1<d0).sum());ratio=np.divide(d1,d0,out=np.full_like(d1,-1),where=d0>0);i,j=np.unravel_index(ratio.argmax(),ratio.shape)
   if ratio[i,j]>worst[0]:worst=(ratio[i,j],(st+i,j))
  i,j=worst[1];x=A[i];y=B[j];u=Q[i];v=T[j];q=lambda p:tuple(Fraction(float(z))for z in p);sq=lambda p,r:sum((i-j)**2 for i,j in zip(q(p),q(r)));s0=sq(x,y);s1=sq(u,v);assert s0>0
  # Use binary32 high pin encodings for an independent coarse upper-stretch witness;
  # subtract maximum possible high rounding radius, without claiming a particular low residual.
  row={'angle':a,'ownerA':ka,'ownerB':kb,'combinations':len(A)*len(B),'over2PairsNumeric':above,'underHalfPairsNumeric':below,'samePointDifferentTarget':zero,'maxRatioNumeric':float(np.sqrt(worst[0])),'witness':{'A':names[ka][i],'B':names[kb][j],'sourceAmm':x.tolist(),'sourceBmm':y.tolist(),'targetAmm':u.tolist(),'targetBmm':v.tolist(),'sourceDistanceMm':float(np.sqrt(float(s0))),'targetDistanceMm':float(np.sqrt(float(s1))),'exactDyadicSqSource':str(s0),'exactDyadicSqTarget':str(s1),'exactDyadicUpperViolation':s1>4*s0}}
  pinpairs.append(row);print(a,ka,kb,above,below,row['maxRatioNumeric'],row['witness']['A'],row['witness']['B'],flush=True)
gridrows=[]
for h in [24.,16.,12.,8.,6.,4.]:
 for phase in itertools.product([0,1],repeat=3):
  pp=np.asarray(phase)*h/2;lo=np.floor((allV.min(0)-pp)/h)*h+pp-h;hi=np.ceil((allV.max(0)-pp)/h)*h+pp+h;n=np.rint((hi-lo)/h).astype(int)+1;nod=np.indices(tuple(n)).reshape(3,-1).T*h+lo;groups={}
  for k,V in fixed.items():
   j,w=g.weights(V,lo,n,h);groups[k]=np.unique(j[w>1e-12])
  collision={ka+'-'+kb:int(len(np.intersect1d(groups[ka],groups[kb]))) for ka,kb in itertools.combinations(groups,2)}
  q={'h':h,'phase':phase,'nodes':int(np.prod(n)),'tetrahedra':int(6*np.prod(n-1)),'ownerNodeCounts':{k:len(v)for k,v in groups.items()},'ownerNodeCollisions':collision,'collisions':sum(collision.values())};gridrows.append(q)
 print('grid',h,sorted([q for q in gridrows if q['h']==h],key=lambda q:(q['collisions'],q['nodes']))[:2],flush=True)
out={'scope':__doc__,'sourceRows':rows,'fixedGroups':{k:len(v)for k,v in fixed.items()},'pairNecessaryUpperStretch':pinpairs,'strongNodeScreen':gridrows,'releaseReady':False};(D/'neighbor-common-screen1430.json').write_text(json.dumps(out,indent=2))
