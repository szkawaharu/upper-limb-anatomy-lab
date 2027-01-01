"""Same actual 135 rig/source-space shoulder witness distances against previously
rendered five-muscle diagnostic, no new composition or anatomical acceptance.
Stock and candidate nearest surface distance on the SAME bone source witness.
D3 middle is tested separately from prior raw middle, not merged silently."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,importlib.util
D=Path('research/20270101-0900');C=Path('../grid0900/d3');R=Path('/tmp/stock-broad0300');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
w=json.load(gzip.open(D/'compact-shoulder-gap-guide0900.json.gz'))['shoulder'];m=json.load(open(C/'manifest.json'));expected=json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'));assert m==expected and H(Path('../grid0900/d3.zip').read_bytes())=='2ffe809eab4925cebcc1a14cce803e33698252eae5656db1eb8a803663682734'
s=json.load(open(R/'receipt.json'));pose=next(x for x in s['poses']if x['angle']==135);assert pose['meta']['bones']==m['rig']['135']
nds=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(nds);nds.loader.exec_module(nd)
rows=[];out=[]
for r in m['rows']:
 k=r['kind'];ww=[x for x in w if x['muscle']==k];rec=next(x for x in s['source']if x['id']==k);points=np.array([x['bonePosedMm']for x in ww])
 def f(n,h,t):
  b=(C/r[n]).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
 hi=f('hi','highSHA','<f4');lo=f('lo','lowSHA','<f4');V=hi.astype(float)+lo;assert H(V.astype('<f8').tobytes())==r['decodedSHA'];F=f('f','facesSHA','<u4')
 def q(d,r,t):
  b=(d/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,t).reshape(-1,3)
 stock=q(R,pose['files'][k],'<f4').astype(float)/S;stockF=q(R/'reference',rec['files']['faces'],'<u4')
 with nd.Mesh(stock,stockF)as M:a,ia,ba,fa,_=M.query(points,threads=2)
 assert np.max(np.abs(a-np.array([x['actualSameMuscleSignedMm']for x in ww])))<1e-8
 with nd.Mesh(V/S,F)as M:b,ib,bb,fb,_=M.query(points,threads=2)
 unc=((fa!=0)&(np.abs(a)>1e-6))|((fb!=0)&(np.abs(b)>1e-6));ok=~unc;delta=b-a;target=np.array([x['softGapDiagnosticMm']for x in ww]);source=np.array([x['originalSignedDistanceMm']for x in ww]);reserve=np.maximum(-source,0);added=np.maximum(-b,0)-reserve;stockAdded=np.maximum(-a,0)-reserve
 row=dict(muscle=k,mode=r['mode'],samples=len(ww),uncertain=int(unc.sum()),improvedSignedDistanceGT05=int(((delta<-.5)&ok).sum()),worsenedSignedDistanceGT05=int(((delta>.5)&ok).sum()),candidateAtOrBelowSoftGap=int(((b<=target)&ok).sum()),stockAtOrBelowSoftGap=int(((a<=target)&ok).sum()),candidateNegative=int(((b<0)&ok).sum()),sourceReserveAdverse010=int(((added>.100001)&ok).sum()),stockSourceReserveAdverse010=int(((stockAdded>.100001)&ok).sum()),maxAddedSourceDepthMm=float(added[ok].max(initial=0)),bothSoftGapAndSourceReserve010=int(((b<=target)&(added<=.100001)&ok).sum()),stockNegative=int(((a<0)&ok).sum()),stockMedianMm=float(np.median(a[ok])),candidateMedianMm=float(np.median(b[ok])),candidateMaxMm=float(b[ok].max()),maxWorseningMm=float(delta[ok].max()),decodedSHA=r['decodedSHA'],releaseReady=False)
 rows.append(row)
 for i,x in enumerate(ww):
  if ok[i] and (b[i]>target[i] or b[i]<0):out.append(dict(muscle=k,mode=r['mode'],bone=x['bone'],boneSourceMm=x['boneSourceMm'],bonePosedMm=x['bonePosedMm'],originalMuscleFace=x['originalMuscleFace'],originalMuscleBary=x['originalMuscleBary'],muscleSourceMm=x['muscleSourceMm'],stockMm=float(a[i]),candidateMm=float(b[i]),candidateFace=int(ib[i]),candidateBary=bb[i].tolist(),sourceSignedMm=x['originalSignedDistanceMm'],softGapDiagnosticMm=float(target[i])))
 print(row,flush=True)
(D/'prior-five-shoulder-comparison0900.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'residualWitnesses':len(out),'releaseReady':False},indent=2));(D/'prior-five-shoulder-residual0900.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
