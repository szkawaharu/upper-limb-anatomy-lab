"""Sample the actual common spatial map gradient at source material locations
whose linear tetrahedron representation inverts. Distinguish local continuum
deformation from straight-element discretization. No geometry or clinical gate change.
"""
from pathlib import Path as P
import numpy as np,json
R=P('research')
source=(R/'pec_three_early_stage1200.py').read_text()
ns={'__name__':'field_diagnostic'}
exec(compile(source[:source.index("src=(R/")],'original field','exec'),ns)
exec(compile(source[source.index('def advance('):source.index('def combine(')],'original advance','exec'),ns)
O=P('test-results/v077-pec-continuum-jacobian1330');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('pecraw1130');E0=folder('early1200');Q=folder('seed1300')
names=['v60PecStern','v60PecAbd','v60PecClav'];raw={};mats={}
for k in names:
 q=np.load(A/k/'source-raw-and-lift.npz');raw[k]=q['positionsMm']
 if k=='v60PecAbd':t=np.load(A/k/'component0-exact-tets.npz')
 else:t=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))
 mats[k]=t
off=np.cumsum([0]+[len(raw[k])for k in names]+[len(mats[k]['nodesMm'])for k in names]);rng=np.random.default_rng(1330)
schedule=[.00025,.000625,.00125,.0025,.005,.01,.02,.04,.08,.12]
def det(A):return np.linalg.det(np.stack([A[:,j]-A[:,0]for j in (1,2,3)],axis=2))
def integrate(V,a,mult):
 U=V.copy();last=0.
 for t in schedule:
  n=max(1,int(np.ceil((t-last)/.0025)))*mult;U=ns['advance'](U,last,t,n);last=t
  if t==a:return U
 raise ValueError(a)
rows=[]
for a in [.02,.12]:
 z=np.load(E0/f'diagnostic-a{a:g}.npz');assert np.array_equal(z['offset'],off);contexts=[]
 for i,k in enumerate(names):
  t=mats[k];W=t['nodesMm'];E=t['elements'];Y=z['coordinatesMm'][off[3+i]:off[4+i]];contexts.append(('original',k,W,E,Y))
 q=np.load(Q/'quality'/'rest.npz');p=np.load(Q/'quality'/f'pose-a{a:g}.npz');contexts.append(('quality','v60PecAbd',q['nodesMm'],q['elements'],p['nodesMm']))
 samples=[];records=[]
 bary=np.vstack([np.full((1,4),.25),np.full((4,4),.1)+np.eye(4)*.6])
 for kind,k,W,E,Y in contexts:
  J=det(Y[E])/det(W[E]);bad=np.flatnonzero(J<=0);good=np.flatnonzero((J>=.9)&(J<=1.1));controls=rng.choice(good,min(8,len(good)),replace=False)
  for i in np.r_[bad,controls]:
   loc=bary@W[E[i]];records.append({'kind':kind,'id':k,'tet':int(i),'linearJ':float(J[i]),'negative':bool(J[i]<=0),'centerMm':loc[0].tolist(),'restVolumeMm3':float(abs(det(W[E[i:i+1]])[0])/6)});samples.extend(loc)
 X=np.array(samples);assert len(X)==len(records)*5
 Jsets=[]
 for h in [.05,.01,.002]:
  V=np.concatenate([X+(np.eye(3)[j]*sign*h)for j in range(3)for sign in [1,-1]])
  Y=integrate(V,a,2 if h>.002 else 4).reshape(6,len(X),3)
  jac=np.stack([(Y[2*j]-Y[2*j+1])/(2*h)for j in range(3)],axis=2);Jsets.append(np.linalg.det(jac).reshape(-1,5))
 for i,r in enumerate(records):
  vv=np.array([j[i]for j in Jsets]);r['sampleJByH']=vv.tolist();r['minSampleJ']=float(vv[-1].min());r['maxSampleJ']=float(vv[-1].max());r['deltaFine']=float(abs(vv[-1]-vv[-2]).max());r['allSampledPositive']=bool((vv[-1]>0).all());r['allSampledBand']=bool(((vv[-1]>=.5)&(vv[-1]<=2)).all())
 summary=[]
 for kind,k,_,_,_ in contexts:
  sub=[r for r in records if r['kind']==kind and r['id']==k and r['negative']];summary.append({'kind':kind,'id':k,'invertedLinearTets':len(sub),'allFiveSampledPositive':sum(x['allSampledPositive']for x in sub),'allFiveSampledBand':sum(x['allSampledBand']for x in sub),'minActualSampleJ':min([x['minSampleJ']for x in sub],default=None),'maxActualSampleJ':max([x['maxSampleJ']for x in sub],default=None),'maxFineDelta':max([x['deltaFine']for x in sub],default=0)})
 row={'a':a,'sampleCount':len(X),'summary':summary,'records':records};rows.append(row);print('CONTINUUM_J',json.dumps({'a':a,'sampleCount':len(X),'summary':summary}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
