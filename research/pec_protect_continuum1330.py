"""Sample differential of the actual endpoint source-gated blended map at
worst linear-inverted material cells. An independent sampled derivative
is not a proof of local continuum positivity or clinical anatomy.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
R=P('research');O=P('test-results/v077-protect-continuum1330');O.mkdir(parents=True,exist_ok=True)
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
def setup(path):
 s=(R/path).read_text();ns={'__name__':'field'}
 exec(compile(s[:s.index('# Exact field velocity')],path,'exec'),ns);return ns
B=setup('pec_three_common_flow1130.py');N=setup('pec_three_normal_guided1230.py')
W=folder('witness1330');wr=json.load(open(W/'receipt.json'));bad=np.array([r['coord']['V']for z in wr['diagnostics']for r in z['records']if r['added']['normal']-r['added']['C']>.1]);tree=cKDTree(np.unique(bad,axis=0))
A=folder('pecraw1130');M=folder('material1330');mr=json.load(open(M/'receipt.json'));rng=np.random.default_rng(1330)
def det(V,E):return np.linalg.det(np.stack([V[E[:,i]]-V[E[:,0]]for i in (1,2,3)],axis=2))
records=[];pts=[];bary=np.vstack([np.full((1,4),.25),np.full((4,4),.1)+.6*np.eye(4)])
for k in ['v60PecStern','v60PecAbd','v60PecClav']:
 if k=='v60PecAbd':q=np.load(A/k/'component0-exact-tets.npz')
 else:q=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))
 V=q['nodesMm'];E=q['elements'];f=M/f'original-{k}-20.npz';r=next(x for x in mr['rows']if x['kind']=='original'and x['id']==k and x['radiusMm']==20.);assert __import__('hashlib').sha256(f.read_bytes()).hexdigest()==r['sha256'];Y=np.load(f)['nodesMm'];de=det(V,E);J=det(Y,E)/de;bad=np.flatnonzero(J<=0);good=np.flatnonzero((J>.9)&(J<1.1))
 chosen=np.unique(np.r_[bad[np.argsort(J[bad])[:8]],bad[np.argsort(-abs(de[bad]))[:8]],rng.choice(bad,min(8,len(bad)),replace=False),rng.choice(good,min(5,len(good)),replace=False)])
 for i in chosen:
  records.append({'id':k,'tet':int(i),'linearJ':float(J[i]),'negative':bool(J[i]<=0),'restVolumeMm3':float(abs(de[i])/6)});pts.extend(bary@V[E[i]])
X=np.array(pts);Jsets=[]
for h,n in [(.02,48),(.005,64)]:
 V=np.concatenate([X+(np.eye(3)[j]*sign*h)for j in range(3)for sign in [1,-1]])
 y0=B['integrate'](V,n,20.,1.);y1=N['integrate'](V,n,20.,1.);w=N['smooth'](tree.query(V)[0]/20.)
 maps=[y0,y1,y0+(y1-y0)*w[:,None]]
 out=[]
 for y in maps:
  Y=y.reshape(6,len(X),3);jac=np.stack([(Y[2*j]-Y[2*j+1])/(2*h)for j in range(3)],axis=2);out.append(np.linalg.det(jac).reshape(-1,5))
 Jsets.append(np.stack(out))
 print('FULL_CONTINUUM_STAGE',json.dumps({'h':h,'steps':n,'samples':len(X)}),flush=True)
summary=[]
for i,r in enumerate(records):
 v=np.array([j[:,i]for j in Jsets]);r['samplesJBaseNormalBlend']=v.tolist();j=v[-1,2];r['minBlendJ']=float(j.min());r['maxBlendJ']=float(j.max());r['maxTwoSettingDifference']=float(abs(v[-1,2]-v[-2,2]).max());r['allBlendPositive']=bool((j>0).all());r['allBlendBand']=bool(((j>=.5)&(j<=2)).all())
for k in ['v60PecStern','v60PecAbd','v60PecClav']:
 z=[r for r in records if r['id']==k and r['negative']];summary.append({'id':k,'sampledLinearNegative':len(z),'allFiveBlendPositive':sum(r['allBlendPositive']for r in z),'allFiveBlendBand':sum(r['allBlendBand']for r in z),'minBlendJ':min(r['minBlendJ']for r in z),'maxBlendJ':max(r['maxBlendJ']for r in z),'maxTwoSettingDifference':max(r['maxTwoSettingDifference']for r in z)})
print('FULL_CONTINUUM_RESULT',json.dumps(summary),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'summary':summary,'records':records,'releaseReady':False},indent=2))
