"""Independent necessary fixed-owner chord test for each existing LAT
material connected chart using immutable exact archived source endpoints
and measured stock bone rigs. A ratio >2 excludes that ambient chart
with a global 2-Lipschitz upper bound; not proof of anatomical impossibility.
Fixed and sliding assumptions remain separate; only the 38 authorised
uncertain scapular proxies omitted in sliding. No field or owner changes."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from scipy.spatial.transform import Rotation
P=Path('research/20261229-2330');R=Path('../grid1830');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
f=P/'native-lat-source2330.npz';assert H(f.read_bytes())=='e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828'
z=np.load(f);X=z['X'];lab=z['labels'];F=z['F'];supp=json.load(open(P/'native-source-supports2330.json'));assert supp['sourceArchiveSHA']==H(f.read_bytes())
groups=[];ids=[];owners=[]
for k in [0,7,8,9]:
 a=supp['sheet'][str(k)];idx=np.flatnonzero(lab==k);I=np.asarray(a['fixed'],int);o=np.asarray(a['owners'],int);assert len(I)==len(o);assert ((I>=0)&(I<len(idx))).all();ids.extend(idx[I]);owners.extend(o)
ids=np.array(ids);owners=np.array(owners);assert len(ids)==877 and (owners==1).sum()==38 and set(owners)=={0,1,2}
# Verify original fixed IDs against independently reconstructed immutable
# archive manifest, not only the handoff description.
m=json.load(open('/tmp/native-lat-field0200/manifest.json'));files=m['files']
def read(k):
 q=files[k];b=(Path('/tmp/native-lat-field0200')/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
assert np.array_equal(read('sourceIndex')[read('pins')],ids) and np.array_equal(read('owners'),owners)
assert np.array_equal(read('sourceFloat32'),(X*S).astype('<f4'))
rigdata=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert rigdata['allPassed']
rows=[]
for pr in rigdata['poses']:
 angle=pr['angle'];rig=pr['meta']['bones']
 Y=X[ids].copy()
 for o,bone in [(1,'scapula'),(2,'humerus')]:
  q=rig[bone];Y[owners==o]=Rotation.from_quat(q['q']).apply(X[ids[owners==o]]-np.array(q['rest'])/S)+np.array(q['p'])/S
 for mode in ['fixed','slide']:
  keep=np.ones(len(ids),bool) if mode=='fixed' else owners!=1
  for group in [0,7,8,'common']:
   groupLab=np.where(lab==9,0,lab);i0=np.flatnonzero(keep if group=='common' else keep&(groupLab[ids]==group));i,j=np.triu_indices(len(i0),1);a,b=i0[i],i0[j];den=np.linalg.norm(X[ids[a]]-X[ids[b]],axis=1);num=np.linalg.norm(Y[a]-Y[b],axis=1)
   zero=(den<1e-9)&(num>1e-8);valid=den>=1e-9;rat=num[valid]/den[valid];ia,ib=a[valid],b[valid];over=rat>2+1e-9;ext=rat.argmax() if len(rat)else None
   rows.append(dict(angle=angle,mode=mode,group=group,pins=len(i0),pairs=len(a),coincidentIncompatible=int(zero.sum()),over2=int(over.sum()),minRatio=float(rat.min())if len(rat)else None,maxRatio=float(rat.max())if len(rat)else None,worst=None if ext is None else dict(sourceIds=[int(ids[ia[ext]]),int(ids[ib[ext]])],ownerCodes=[int(owners[ia[ext]]),int(owners[ib[ext]])],sourceDistanceMm=float(den[valid][ext]),posedDistanceMm=float(num[valid][ext]))))
r=dict(scope=__doc__,archiveSHA=H(f.read_bytes()),pins=877,scapularProxyPins=38,sourceOwnerGroups={str(k):int((owners==k).sum())for k in [0,1,2]},rows=rows,releaseReady=False);(R/'lat-owner-pair1830.json').write_text(json.dumps(r,indent=2)+'\n')
for q in rows:
 if q['angle'] in (0,90,135,171):print(q['angle'],q['mode'],q['group'],q['pins'],q['over2'],q['coincidentIncompatible'],q['maxRatio'],flush=True)
