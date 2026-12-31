"""Exact-current contacting child witnesses, source-owner support and
separation-axis screening at measured neighbor vs 135. SAT gap is not a
volumetric penetration depth. No owner reassignment or acceptance."""
from pathlib import Path
import json,gzip,numpy as np,hashlib
D=Path('../grid1400');G=Path('../grid0000');S=.00555
base='direct-broad-normal0000';tag='direct-neighbor-postant-guard0000'
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")]);H=lambda b:hashlib.sha256(b).hexdigest()
def load(t,root,angle):
 P=D/(t+'-parts');r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']=='v60DeltMid');z=np.load(D/(t+'.npz'))
 def rd(p,typ,h,shape=3):b=p.read_bytes();assert H(b)==h;return np.frombuffer(b,typ).reshape(-1,shape)
 X=rd(P/'v60DeltMid-source-mm.bin','<f8',r['sourceMmSHA']);Y=rd(P/'v60DeltMid-decoded.bin','<f8',r['decodedSHA'])/S;F=rd(P/'v60DeltMid-faces.bin','<u4',r['facesSHA']);J,W=weights(X,z['lo'],z['n'],float(z['step']));pin=np.union1d(z['pinScapula'],z['pinHumerus']);isfixed=np.all(np.isin(J,pin)|(W<1e-12),axis=1)
 s=json.load(open(root/'receipt.json'));pose=next(q for q in s['poses']if q['angle']==angle);q=next(q for q in s['source']if q['id']=='v60DeltAnt');A=rd(root/pose['files']['v60DeltAnt']['name'],'<f4',pose['files']['v60DeltAnt']['sha']).astype(float)/S;AF=rd(root/'reference'/q['files']['faces']['name'],'<u4',q['files']['faces']['sha']);aw=rd(root/'reference'/q['files']['weights']['name'],'<f4',q['files']['weights']['sha'],1).ravel();ap=(aw==0)|(aw==1)
 led=json.load(gzip.open(P/'v60DeltMid--v60DeltAnt-ledger.json.gz'));rows=[]
 for x in led['witnesses']:
  i,j=x['childA'],x['childB'];gap,ax=sat(Y[F[i]],A[AF[j]])
  rows.append(dict(parentPair=[x['parentA'],x['parentB']],childPair=[i,j],midFixedVertices=int(isfixed[F[i]].sum()),antRigidWeightVertices=int(ap[AF[j]].sum()),axisGapMm=float(gap),axis=ax.tolist(),midSourceCenterMm=X[F[i]].mean(0).tolist(),midPoseCenterMm=Y[F[i]].mean(0).tolist(),kind=x['kind']))
 return rows
a=load(base,Path('/tmp/stock-component1000'),135);b=load(tag,Path('/tmp/stock-neighbor0000'),134.5);aSet={tuple(q['parentPair'])for q in a};bSet={tuple(q['parentPair'])for q in b}
def summary(rows):
 d=np.maximum(-np.array([x['axisGapMm']for x in rows]),0);return dict(count=len(rows),allMidFixed=sum(x['midFixedVertices']==3 for x in rows),partMidFixed=sum(0<x['midFixedVertices']<3 for x in rows),allAntRigidWeight=sum(x['antRigidWeightVertices']==3 for x in rows),gapAbsQuantiles=np.quantile(d,[0,.25,.5,.75,.9,.95,1]).tolist(),below001=int((d<.01).sum()),below005=int((d<.05).sum()))
groups={'135all':a,'134p5all':b,'persist':[x for x in b if tuple(x['parentPair'])in aSet],'new':[x for x in b if tuple(x['parentPair'])not in aSet],'removed135':[x for x in a if tuple(x['parentPair'])not in bSet]}
out=dict(scope=__doc__,summary={k:summary(v)for k,v in groups.items()},rows135=a,rows134p5=b,releaseReady=False);print(out['summary']);(G/'neighbor-midant-diagnosis0000.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));(G/'neighbor-midant-diagnosis-summary0000.json').write_text(json.dumps({k:v for k,v in out.items()if k not in ['rows135','rows134p5']},indent=2))
