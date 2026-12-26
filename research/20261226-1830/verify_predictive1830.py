"""Independent p90 ordinary WebKit position and analytical pin verification.
Other muscles intentionally stock; real iPhone/iPad not tested."""
from pec_chart2030 import *
O=P('recovery1226-1830/work');D=O/'dynamic-codec-predictive1830-compare';T=P('recovery1226-1730/work/next80');p=D/'receipt.json';r=J(p);assert r['allPassed'];c=PecChart(T/'1730-p90-trap-0-80-final-joined.npz');r0=J(T/'1730-rig-plane90-80-dense.json');R={round(x['elev']*32):x['bones']for x in r0['rows']if x['plane']==90};rows=[]
for row in r['rows']:
 assert row['plane']==90 and row['glError']==0 and len(row['all'])==17
 e=row['angle'];st=round(e*32);b=row['snapshot']['bones']
 if not row['positions']:continue
 meta=row['positions']['trap'];f=D/meta['name'];assert H(f)==meta['SHA'];actual=np.fromfile(f,'<f4').reshape(-1,3);assert actual.shape==c.X.shape
 k=min(len(c.A)-2,int(np.searchsorted(c.A,e,'right')-1));t=(e-c.A[k])/(c.A[k+1]-c.A[k]);pred=(1-t)*c.Q[k].astype(float)+t*c.Q[k+1].astype(float)
 z=R[st]['clavicle'];b1=b['clavicle'];errQ=min(N(np.array(z['q'])-b1['q']),N(np.array(z['q'])+b1['q']));errP=N(np.array(z['p'])-b1['p']);assert errQ<1e-12 and errP<1e-12
 pred[c.C==1]=c.X[c.C==1]*s;pred[c.C==2]=Rotation.from_quat(z['q']).apply(c.X[c.C==2]*s-np.array(z['rest']))+np.array(z['p'])
 expected=pred.astype('<f4');mm=N((actual.astype(float)-pred)/s);free=int(np.any(actual[c.C==0].view('u4')!=expected[c.C==0].view('u4'),axis=1).sum());assert not free and mm.max()<.001
 rows.append(dict(elev=e,yaw=row['yaw'],maxErrMm=float(mm.max()),freeBitMismatch=free,rigQError=float(errQ),rigPError=float(errP)))
for g in r['gestures']:
 assert g['missing']==0 and g['end']['p']==90;print('gesture',g['up'],g['end'],[(x['angle'],x['plane'],list(x['rows']))for x in g['drawn']],flush=True)
o=O/'1830-predictive-bitproof.json';o.write_text(json.dumps(dict(scope=__doc__,receiptSHA=H(p),sourceSHA=H(c.path),rigSHA=H(T/'1730-rig-plane90-80-dense.json'),rows=rows,maxErrorMm=max(x['maxErrMm']for x in rows),allPassed=True),indent=2));print('buffers',len(rows),'maxerr',max(x['maxErrMm']for x in rows),H(o),flush=True)
