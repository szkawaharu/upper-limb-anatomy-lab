"""Original stock vs native source-mapped diagnostic at low control
angles. Not clinical validation or an accepted source-native candidate."""
from pathlib import Path
import numpy as np,json,hashlib
R=Path('research');D=Path('../../work1100/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels']
P0=Path('/tmp/stock-native1100');rr=json.load(open(P0/'receipt.json'));assert rr['allPassed'];r0=next(z for z in rr['source']if z['id']=='v59Lat')
def read(p,a,t):
 b=(p/a['name']).read_bytes();assert H(b)==a['sha'];return np.frombuffer(b,t).reshape(-1,3)
SR=read(P0/'reference',r0['files']['rest'],'<f4').astype(float)/S;SF=read(P0/'reference',r0['files']['faces'],'<u4');q=np.load('../../work0800/results/v59Lat-stock-map0800.npz');mf=q['face'];bary=q['bary'];pins=rd('sourceIndex')[rd('pins')];ow=rd('owners')
from scipy.spatial.transform import Rotation
rig=json.load(open(D/'rig-low-partial1100.json'))
def measure(x,v,f):
 a=x[f];b=v[f];e=N(a-a[:,[1,2,0]]);c=N(b-b[:,[1,2,0]]);r=c/e;ar=N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]));br=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]));l=N(a[:,1]-a[:,0]);u=(a[:,1]-a[:,0])/l[:,None];d=np.einsum('ij,ij->i',a[:,2]-a[:,0],u);h=ar/l;g=np.stack([(b[:,1]-b[:,0])/l[:,None],((b[:,2]-b[:,0])-d[:,None]*(b[:,1]-b[:,0])/l[:,None])/h[:,None]],axis=-1);s=np.linalg.svd(g,compute_uv=False)
 return {'edgesBad':int(((r<.5)|(r>2)).sum()),'areaBad':int(((br/ar<.5)|(br/ar>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'min':float(s[:,1].min()),'max':float(s[:,0].max())}
rows=[]
for a in [0,1,2,5,10]:
 r=next(z for z in rr['poses']if z['angle']==a);SV=read(P0,r['files']['v59Lat'],'<f4').astype(float)/S;V=X+np.einsum('ij,ijk->ik',bary,(SV-SR)[SF[mf]])
 p=X[pins].copy()
 for k,name in [(1,'scapula'),(2,'humerus')]:
  z=ow==k;t=rig[f'{a:g}'][name];p[z]=Rotation.from_quat(t['q']).apply(p[z]-np.asarray(t['rest'])/S)+np.asarray(t['p'])/S
 diff=N(V[pins]-p)
 report={'angle':a,'stock':measure(SR,SV,SF),'sourceMapped':measure(X,V,F),'pinError':{int(k):np.quantile(diff[ow==k],[0,.5,.95,1]).tolist()for k in np.unique(ow)}}
 rows.append(report);print(report,flush=True)
(D/'neutral-source-audit1100.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
