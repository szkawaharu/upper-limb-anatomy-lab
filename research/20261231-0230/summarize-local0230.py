import json,numpy as np,hashlib,gzip
from pathlib import Path
D=Path('work0230trap');Q=Path('/tmp/trap-field-diagnostic0230');R=Path('/tmp/stock-trap0230');H=lambda x:hashlib.sha256(x).hexdigest()
rows=[];full={}
for rad in [12,121,122,123,124,125,126]:
 for a in [30,60]:
  s=json.load(open(D/f'contacts-stock-{a}/receipt.json'));c=json.load(open(D/f'contacts-local-{rad}-{a}/receipt.json'));assert c['all16']and s['all16']and c['sourceFacesSHA']==s['sourceFacesSHA'] and c['sourceRestSHA']==s['sourceRestSHA']
  added=removed=0;changes=[]
  for sr,cr in zip(s['rows'],c['rows']):
   A={tuple(x[:2])for x in sr['newWitnesses']};B={tuple(x[:2])for x in cr['newWitnesses']}
   added+=len(B-A);removed+=len(A-B)
   if A!=B:changes.append({'muscle':sr['muscle'],'added':sorted(B-A),'removed':sorted(A-B)})
  rows.append({'radiusCode':rad,'angle':a,'stock':s['summary'],'candidate':c['summary'],'addedPairIDs':added,'removedPairIDs':removed,'changes':changes})
  full[f'local-{rad}-{a}']=c
for mode in ('stock','candidate'):
 for a in (30,60):full[f'{mode}-{a}']=json.load(open(D/f'contacts-{mode}-{a}/receipt.json'))
(D/'local-contact-comparison0230.json').write_text(json.dumps({'scope':'Exact same topology source-separated pair identities across all16 neighbors; no continuum or clinical qualification. Every tested candidate adds pair IDs at 30 degrees and fails.', 'rows':rows,'releaseReady':False},indent=2))
(D/'all-contact-receipts0230.json.gz').write_bytes(gzip.compress(json.dumps(full,separators=(',',':')).encode(),mtime=0))
H0=json.load(open(D/'flap-provenance0230.json'))['rows'];F=np.fromfile(R/'reference/v59TrapUpper-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference/v59TrapUpper-rest.bin','<f4').reshape(-1,3).astype(float)
out=[]
for a in (30,60):
 roi=next(z for z in H0 if z['angle']==a);ids=roi['sourceVertexIDs'];d=np.fromfile(Q/f'diagnostic-{a}.f64','<f8').reshape(-1,18);b=np.fromfile(Q/f'base-{a}.f32','<f4').reshape(-1,3).astype(float);v=np.fromfile(Q/f'v59TrapUpper-{a}.f32','<f4').reshape(-1,3).astype(float)
 E=np.unique(np.sort(F[roi['sourceTriangleIDs']][:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);e=np.linalg.norm(X[E[:,0]]-X[E[:,1]],axis=1);s=np.linalg.norm(v[E[:,0]]-v[E[:,1]],axis=1)/e;t=np.linalg.norm(b[E[:,0]]-b[E[:,1]],axis=1)/e
 top=[]
 for k in np.argsort(s)[-10:][::-1]:
  i,j=E[k];top.append({'edge':[int(i),int(j)],'stockRatio':float(s[k]),'baseRatio':float(t[k]),'restTransverseMm':(d[[i,j],5]/.00555).tolist(),'directionDot':float(np.dot(d[i,14:17],d[j,14:17])),'tangentDot':float(np.dot(d[i,11:14],d[j,11:14]))})
 out.append({'angle':a,'diagnosticSHA':H((Q/f'diagnostic-{a}.f64').read_bytes()),'baseSHA':H((Q/f'base-{a}.f32').read_bytes()),'stockSHA':H((Q/f'v59TrapUpper-{a}.f32').read_bytes()),'topEdges':top,'roiIDs':ids,'roiDiagnosticRows':d[ids].tolist()})
(D/'flap-field-proof0230.json').write_text(json.dumps({'scope':'Actual-rig CPU replay diagnostic exact source; narrow transverse frames can amplify fiber shifts. Bone-only base is reference not candidate acceptance.','rows':out,'releaseReady':False},indent=2))
