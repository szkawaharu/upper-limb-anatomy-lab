"""Pack only accepted whole-LAT active H3 optimizer stages.
Preserve exact NPZ and metadata bytes, optional earlier accepted secant field,
immutable source guide identities and original common source membership.
Artificial fractions are NOT poses or anatomically accepted surfaces.
Restored solver rechecks the true pin equations and all hard guards."""
from pathlib import Path
import sys,hashlib,json,io,time
import numpy as np
H=lambda b:hashlib.sha256(b).hexdigest();R=Path(__file__).resolve().parent
cmd,tag,filename=sys.argv[1:];p=Path(filename);j=p.with_suffix('.json');m=R/(tag+'-recovery1030.json')
def validate(a,b):
 q=json.loads(b);assert H(a)==q['fileSHA'] and q['sourceGroups']==list(range(9)) and not q['releaseReady'];z=np.load(io.BytesIO(a))
 assert np.array_equal(z['sourceIndices'],np.arange(113999)) and np.array_equal(z['n'],[65,136,37]) and np.array_equal(z['lo'],[-21.,-150.,0.]) and len(z['activeNodes'])==35866 and z['activeField'].shape==(35866,3) and q['occupancy']['retainedMaterialOrAmbiguousCells']==26776
 assert H(z['activeField'].tobytes())==q['fieldSHA'] and np.isfinite(z['activeField']).all()
 x=q['metrics'];assert not(x['badTets'] or x['localMonotoneBadTets'] or x['boneGuard']['violations'] or x['boneGuard']['uncertain'] or x['guard']['patchGapCount'] or x['guard']['signedDepthCount'])
 assert q['guideSHAs']==['c257e824e15388a172029f816016d61e2c2f5a2e0e8677db0a6603cf41e769ca','2034baeef1521db928b496f6a4dcedb2bd0ec44f1db1ad0c45c21f52024747a2'] and q['reciprocalGuideSHA']=='bd46cf06a782bec0947ae26a07c9ea4221d676914751235c291b3a88867e7adb'
 if 'priorField' in z.files:
  assert H(z['priorField'].tobytes())==q['priorFieldSHA'] and 0<=q['priorFraction']<q['fraction'] and z['priorField'].shape==z['activeField'].shape and np.isfinite(z['priorField']).all()
  # The resumed optimizer independently calculates the prior field's gates
  # and its exact owner equation before allowing predictor use.
 return q
if cmd=='pack':
 for _ in range(30):
  a=p.read_bytes();b=j.read_bytes();q=json.loads(b)
  if H(a)==q['fileSHA']:break
  time.sleep(.1)
 else:raise RuntimeError('checkpoint race')
 q=validate(a,b);parts=[]
 for i in range(0,len(a),150000):
  z=a[i:i+150000];f=R/(tag+f'-1030.part{i//150000:02d}');f.write_bytes(z);parts.append({'name':f.name,'bytes':len(z),'sha':H(z)})
 m.write_text(json.dumps({'scope':__doc__,'tag':tag,'fraction':q['fraction'],'fileSHA':H(a),'metadataSHA':H(b),'metadataText':b.decode(),'parts':parts,'releaseReady':False},indent=2))
 print('packed',tag,q['fraction'],len(a),len(parts))
elif cmd=='restore':
 r=json.load(open(m));parts=[]
 for x in r['parts']:
  z=(R/x['name']).read_bytes();assert H(z)==x['sha'] and len(z)==x['bytes'];parts.append(z)
 a=b''.join(parts);b=r['metadataText'].encode();assert H(a)==r['fileSHA'] and H(b)==r['metadataSHA'];q=validate(a,b)
 p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(a);j.write_bytes(b);print('restored',tag,q['fraction'])
else:raise ValueError(cmd)
