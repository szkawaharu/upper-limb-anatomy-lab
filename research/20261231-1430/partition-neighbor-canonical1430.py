"""Exact source-only partition of three original neighboring raw-material
views (rhomboid major/minor, levator) using their exact binary64 world
source and rational mm conversion. Parent schedules preserved, including
four original minor nonmanifold edges; no topology repair/waiver."""
from pathlib import Path
import sys,json,hashlib,numpy as np
from fractions import Fraction as Q
S=Q(111,20000)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
P=Path('../grid1400/neighbor-raw1430');D=Path('../grid1400/neighbor-canonical1430');D.mkdir(exist_ok=True)
if not(len(sys.argv)>4 and sys.argv[3]=='worker'):
 H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));verts=[];faces=[];worlds=[];mms=[];ranges=[];n=0;f0=0
 for k in ['v58RhomboidMajor','v58RhomboidMinor','v58Levator']:
  a=next(x for x in r['rows']if x['id']==k);b=(P/f'{k}-rawAtlas.bin').read_bytes();w=(P/f'{k}-rest64.bin').read_bytes();c=(P/f'{k}-faces.bin').read_bytes();V=np.frombuffer(b,'<f8').reshape(-1,3);rawmm=np.array([[float(x)for x in mm(v)]for v in V],'<f8');rawW=np.array([[float(x*S)for x in mm(v)]for v in V],'<f8');assert np.max(np.abs(rawW-np.frombuffer(w,'<f8').reshape(-1,3)))<2e-15;worlds.append(rawW);mms.append(rawmm);F=np.frombuffer(c,'<u4').reshape(-1,3)
  assert len(V)==a['exactVertices'] and len(F)==a['exactFaces']and a['sourceExact']and a['materialOK']
  ranges.append({'id':k,'vertexStart':n,'vertexEnd':n+len(V),'faceStart':f0,'faceEnd':f0+len(F),'sourceAtlasSHA':H(b),'approxWorldSHA':H(w),'facesSHA':H(c),'sourceEdgeFour':a['sourceEdgeFour']});verts.append(V);faces.append(F+n);n+=len(V);f0+=len(F)
 V=np.concatenate(verts);F=np.concatenate(faces);X64=np.concatenate(mms);XW=np.concatenate(worlds);m={'scope':__doc__,'ranges':ranges,'files':{}}
 for k,name,A in [('sourceFloat32','rawAtlas.f64',V),('faces','faces.u32',F),('canonicalSourceMm','canonical-mm.f64',X64),('canonicalSourceWorld','canonical-world.f64',XW)]:
  b=A.tobytes();(D/name).write_bytes(b);m['files'][k]={'file':name,'sha256':H(b),'dtype':str(A.dtype),'shape':A.shape}
 (D/'manifest.json').write_text(json.dumps(m,indent=2))
else:assert (D/'manifest.json').is_file()
s=Path('research/20261231-1200/partition-common-parallel1200.py').read_text().replace("P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))","P=Path('../grid1400/neighbor-canonical1430');M=json.load(open(P/'manifest.json'))").replace("../grid1200/partition-h","../grid1400/neighbor-canonical-partition-h")
s=s.replace("X64=X.astype(float)/float(S)","X64=np.fromfile(P/'canonical-mm.f64','<f8').reshape(-1,3)")
s=s.replace("src=Path('research/20261231-1000/partition16-1000.py').read_text()","src=Path('research/20261231-1000/partition16-1000.py').read_text().replace(\"P=Path('/tmp/native-lat-field0200')\",\"P=Path('../grid1400/neighbor-canonical1430')\").replace(\"def src(i):return tuple(Q.from_float(float(x))/S for x in X[i])\",\"def src(i):\\n a,b,c=[Q(float(x))for x in X[i]];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)\").replace(\"X64=X.astype(float)/float(S)\",\"X64=np.fromfile(P/'canonical-mm.f64','<f8').reshape(-1,3)\")")
# Exact original world -> exact mm in worker remains unchanged.
s=s.replace("_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)","""EU,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(np.isin(cnt,[2,4]))
SE=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);SE,sc=np.unique(SE,axis=0,return_counts=True);assert np.all(np.isin(sc,[2,4]))
expected4=set()
for a,b in SE[sc==4]:
 a,b=int(a),int(b);start=tuple(Q.from_float(float(x))/S for x in X[a]);end=tuple(Q.from_float(float(x))/S for x in X[b]);ax=next(k for k in range(3)if start[k]!=end[k])
 seq=[(Q(0),a),(Q(1),b)]
 for key,idx in edge.items():
  if key[:2]==(a,b):seq.append(((Q(key[2][ax])-start[ax])/(end[ax]-start[ax]),idx))
 seq.sort();expected4.update(tuple(sorted((x[1],y[1]))) for x,y in zip(seq,seq[1:]))
assert expected4=={tuple(map(int,v))for v in EU[cnt==4]}
edgeProof={'sourceIncidence2':int((sc==2).sum()),'sourceIncidence4':int((sc==4).sum()),'childIncidence2':int((cnt==2).sum()),'childIncidence4':int((cnt==4).sum()),'allOriginalIncidence4SegmentsPreserved':True}""")
s=s.replace("'<f4');stem='common-source-partition1200'","'<f8');stem='neighbor-canonical-partition1430'").replace("source=np.concatenate([X,new])","source=np.concatenate([np.fromfile(P/'canonical-world.f64','<f8').reshape(-1,3),new])").replace("'closedEdgeIncidence2':True","'closedEdgeIncidence2':bool(not expected4),'sourceEdgeIncidenceProof':edgeProof")
assert 'sourceEdgeIncidenceProof' in s and 'Q(17,10)' in s
exec(compile(s,'neighbor-partition','exec'))
