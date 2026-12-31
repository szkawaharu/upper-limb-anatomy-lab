"""Independent exact dyadic squared-distance witnesses for the ambient
global 2-Lipschitz bound at measured 171 degrees. The source and posed Float32
pin coordinates are exact stored values. No claim that a folded tissue
surface has the same intrinsic path length as Euclidean distance."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation as R
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32');ids=rd('sourceIndex')[rd('pins')];own=rd('owners');group=dict(zip(ids.tolist(),own.tolist()))
inp=Path('research/20261231-0930/high-angle-owner-separation0930.json');d=json.load(open(inp));rfile=Path('research/20261231-0330/stock-broad-receipt0330.json.gz');r=json.load(gzip.open(rfile));assert r['allPassed'];b=next(x for x in r['poses']if x['angle']==171)['meta']['bones']
def tr(v,k):
 if k==0:return v.astype(float)
 q=b['scapula' if k==1 else 'humerus'];rot=np.array(q['q'][:3]);w=q['q'][3];x=v.astype(float)-q['rest'];t=2*np.cross(rot,x);z=x+w*t+np.cross(rot,t)+q['p']
 other=R.from_quat(q['q']).apply(x)+q['p'];assert np.max(np.abs(z-other))<1e-12
 return z
def ds(a,b):return sum((Q.from_float(float(x))-Q.from_float(float(y)))**2 for x,y in zip(a,b))
rows=[]
for rr in d['rows']:
 if rr['angle']!=171 or not rr['euclideanStretchOver2']:continue
 i,j=rr['worstPins'];x,y=X[i],X[j];a,c=tr(x,group[i]).astype('<f4'),tr(y,group[j]).astype('<f4')
 src=ds(x,y);posed=ds(a,c);assert posed>4*src
 rows.append({'modeApplicability':rr['mode'],'groups':[group[i],group[j]],'ids':[i,j],'sourceFloat32':[x.tolist(),y.tolist()],'posedRequiredFloat32':[a.tolist(),c.tolist()],'sourceSquaredExact':str(src),'posedSquaredExact':str(posed),'posedMinus4SourceSquaredExact':str(posed-4*src),'euclideanRatio':float((posed/src)**Q(1,2)),'sourceGraphPathContradictions':len(rr['necessaryPathFailures'])})
q={'scope':__doc__,'sourceSHA':M['files']['sourceFloat32']['sha256'],'rigReceiptSHA':H(rfile.read_bytes()),'priorDiagnosticSHA':H(inp.read_bytes()),'rows':rows,'releaseReady':False};Path('research/20261231-0930/high-angle-owner-witness0930.json').write_text(json.dumps(q,indent=2));print(rows)
