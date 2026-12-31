"""Reconstruct immutable source and actual displayed neighbor meshes
at 134.5/134.75/135, deduplicated when geometry is identical. Exact SHA
links to prior actual split buffers, not stock substitutes for deltoids."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../grid1400');G=Path('../grid0100');P=Path('../grid0030/midpoint-payload-ci');O=G/'neighbors';O.mkdir(exist_ok=True);R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda x:hashlib.sha256(x).hexdigest();m=json.load(open(P/'manifest.json'));sr=json.load(open(R/'receipt.json'));assert sr['allPassed']
def rd(p,t,h,dim=3):
 b=p.read_bytes();assert H(b)==h,(p,h,H(b));return np.frombuffer(b,t).reshape(-1,dim)
def payload(row):
 hi=rd(P/row['hi'],'<f4',row['highSHA']);lo=rd(P/row['lo'],'<f4',row['lowSHA']);F=rd(P/row['f'],'<u4',row['facesSHA']);V=hi.astype(float)+lo;assert H(V.tobytes())==row['decodedSHA'];return V,F
def files(k,unit,X,F0,F,parent):
 names={};vals=[('source',X),('source-faces',F0),('faces',F),('parents',parent)]
 assert len(parent)==len(F)and np.array_equal(np.unique(parent),np.arange(len(F0)))
 for key,v in vals:
  p=O/f'{k}-{key}.bin';b=v.tobytes();p.write_bytes(b);names[key]=dict(path=str(p),hash=H(b),dtype=v.dtype.str)
 return dict(sourceUnits=unit,files=names)
row=next(x for x in m['rows']if x['kind']=='v59TrapUpper'and x['mode']=='base');V,F=payload(row)
old=json.load(open('research/20261231-1800/upper135-local-h6-transfer1800-part-receipt.json'));q=np.load('../grid1800/upper132-local-h6-1800-source1800/source.npz');X=rd(D/'trap/trap-rest-mm.f64','<f8',old['sourceSHA']);F0=rd(D/'trap/trap-faces.u32','<u4',old['sourceFacesSHA']);pa=q['parents'];assert H(pa.tobytes())==old['parentSHA'] and np.array_equal(q['faces'],F)and H(q['sourceMm'].tobytes())==old['sourceMmSHA']
static={'v59TrapUpper':files('v59TrapUpper','mm',X,F0,F,pa)}
p=O/'v59TrapUpper-actual.bin';V.tofile(p);static['v59TrapUpper']['files']['positions']=dict(path=str(p),hash=H(V.tobytes()),dtype=V.dtype.str)
# Deltoid source partition is recovered once and mapped to exact child order.
a=np.load(D/'shared-midpost-canonical-partition-h6-p000/shared-midpost-canonical-partition2100.npz');F=a['faces'];pa=a['parent'];raw=np.fromfile(D/'shared-midpost-canonical2100/rawAtlas.f64','<f8').reshape(-1,3);rg=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges']
source={}
for q in rg:
 k=q['id'];s0,e0=q['vertexStart'],q['vertexEnd'];f0,f1=q['faceStart'],q['faceEnd'];mask=(pa>=f0)&(pa<f1);ix=np.union1d(np.arange(s0,e0),np.unique(F[mask]));FF=np.searchsorted(ix,F[mask]).astype('<u4');pp=(pa[mask]-f0).astype('<u4');X=raw[s0:e0];F0=np.fromfile(D/'../grid1500/deltoid-raw'/f'{k}-faces.bin','<u4').reshape(-1,3)
 old=json.load(open('research/20270101-0000/direct-broad-normal0000-parts.json'));r=next(x for x in old['rows']if x['id']==k);assert H(X.tobytes())==r['sourceWorldOrMmSHA'] and H(F0.tobytes())==r['sourceFacesSHA']and H(FF.tobytes())==r['facesSHA']and H(pp.tobytes())==r['parentSHA'];source[k]=files(k,'atlas',X,F0,FF,pp)
# Other stock poses: same immutable source world and source-face index identity.
for q in sr['source']:
 k=q['id']
 if k in ['v59TrapUpper','v59TrapMiddle','v60DeltMid','v60DeltPost']:continue
 f=q['files'];X=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']);F=rd(R/'reference'/f['faces']['name'],'<u4',f['faces']['sha']);source[k]=files(k,'world',X,F,F,np.arange(len(F),dtype='<u4'))
modes={134.5:'neighbor',134.75:'middle',135.:'candidate'};byId={};angles={}
for a,mode in modes.items():
 pose=next(x for x in sr['poses']if x['angle']==a);angles[str(a)]=[]
 for k in ['v59TrapUpper',*source]:
  if k in static:entry=static[k]
  elif k in ['v60DeltMid','v60DeltPost']:
   row=next(q for q in m['rows']if q['kind']==k and q['mode']==mode);V,F=payload(row);assert H(F.tobytes())==source[k]['files']['faces']['hash'];p=O/f'{k}-{a}-actual.bin';V.tofile(p);entry=dict(source[k],files=dict(source[k]['files'],positions=dict(path=str(p),hash=H(V.tobytes()),dtype=V.dtype.str)))
  else:
   q=pose['files'][k];p=R/q['name'];assert H(p.read_bytes())==q['sha'];entry=dict(source[k],files=dict(source[k]['files'],positions=dict(path=str(p),hash=q['sha'],dtype='<f4')))
  h=entry['files']['positions']['hash'];key=k+'_'+h[:12]
  if key not in byId:byId[key]=dict(entry,id=key,muscle=k,angles=[])
  byId[key]['angles'].append(a);angles[str(a)].append(key)
 assert len(angles[str(a)])==16
out=dict(scope=__doc__,neighbors=list(byId.values()),byAngle=angles,releaseReady=False);(G/'actual-neighbors0100.json').write_text(json.dumps(out,indent=2));print('groups',len(byId),'angles',[(k,len(v))for k,v in angles.items()])
