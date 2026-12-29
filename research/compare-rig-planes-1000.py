"""Coordinate-invariant comparison of exact original viewer model orientation curve against
previous independently verified active Aliaj et al. v6 relative rotations.
Proxy GH--EL versus torso +Y is not a measured ISB axis; ranges are observed sample extrema.
No patient-specific or clinical inference, and no rig changes."""
from pathlib import Path as P
import json,numpy as np,hashlib
from scipy.spatial.transform import Rotation as R
D=P('test-results/v077-rig-planes-1000');a=json.load(open(D/'receipt.json'));assert a['complete'];S=P('/tmp/active0330');p=next(S.rglob('receipt.json'));b=p.read_bytes();assert hashlib.sha256(b).hexdigest()=='ae02811b2b8b4b9940a4e4126da3b2d13fbfb0020e5bf13d2962e7a065d76209';source=json.loads(b);assert source['complete']
agg=source['aggregate'];ref=json.load(open('research/v077-20261229-0330-original-p90-rig.json'))['poses']
def frame(p):
 s=R.from_quat(p['bones']['scapula']['q']);h=R.from_quat(p['bones']['humerus']['q']);return {'HT':h,'ST':s,'GH':s.inv()*h}
def refFrame(p):
 s=R.from_quat(p['scapula']['q']);h=R.from_quat(p['humerus']['q']);return {'HT':h,'ST':s,'GH':s.inv()*h}
def relative(a,b):return {k:float(np.degrees((a[k].inv()*b[k]).magnitude()))for k in a}
rows=[]
for r in a['rows']:
 plane=r['plane'];motion='CA'if plane==0 else 'FE'if plane==90 else 'SA';nominal={int(k):v for k,v in r['nominal'].items()};proxy={int(k):v['pose']for k,v in r['brackets'].items()if v['qualified']}
 assert set(proxy)=={50,55,90}
 if plane==90:
  err=max(float(np.degrees((frame(nominal[k])[x].inv()*refFrame(ref[str(k)])[x]).magnitude()))for k in nominal for x in ['HT','ST','GH'])
  # Browser and prior model evaluation must agree before cross-plane interpretation.
  print('FE_REFERENCE_ORIENTATION_ERROR_DEG',err,flush=True);assert err<1e-3
 for label,d in [('nominal',nominal),('atlasGH_EL_proxy_matched',proxy)]:
  for i,j in [(50,55),(55,90),(50,90)]:
   pair=f'{i}-{j}';v=relative(frame(d[i]),frame(d[j]));obs=agg[motion][pair];row={'modelPlane':plane,'activeMotion':motion,'matching':label,'interval':pair,'modelNominalAngles':[d[i]['nominalElev'],d[j]['nominalElev']],'modelProxyAngles':[d[i]['proxyHT'],d[j]['proxyHT']],'comparison':{}}
   for k,x in v.items():
    rr=obs[k];row['comparison'][k]={'modelDeg':x,'observed':rr,'withinObservedMinMax':bool(rr['min']<=x<=rr['max']),'modelMinusMedian':float(x-rr['median'])}
   rows.append(row)
   print('ACTIVE_RIG',json.dumps(row),flush=True)
result={'scope':__doc__,'sourceArtifactReceiptSHA':hashlib.sha256(b).hexdigest(),'sourceAggregate':agg,'modelRows':rows,'releaseReady':False};(D/'comparison.json').write_text(json.dumps(result,indent=2))
