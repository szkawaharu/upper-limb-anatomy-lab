"""Exact derived LOD source triangle partition on the original
ambient field lattice. Raw source coordinates and true pins unchanged,
display LOD geometry is separate and not a replacement for raw material."""
from pathlib import Path
import sys,json,hashlib,numpy as np
from fractions import Fraction as Q
S=Q(111,20000);G=Path('../grid0300');P=Path('../grid0200/lower-raw');D=G/'lower-lod-broad-next-canonical0300';D.mkdir(exist_ok=True)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
if not(len(sys.argv)>4 and sys.argv[3]=='worker'):
 H=lambda b:hashlib.sha256(b).hexdigest();k='v59TrapLower';tag='lower-lod-broad-next0300';z=np.load(G/(tag+'.npz'));proof=json.load(open(G/(tag+'-contact-proof0230.json')));assert H((G/(tag+'.npz')).read_bytes())==proof['sha']
 X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F0=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);V=X[z['sourceVertexIds']];F=z['faces'].astype('<u4');E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,count=np.unique(E,axis=0,return_counts=True);assert np.all(count==2)
 rawmm=np.array([[float(x)for x in mm(v)]for v in V],'<f8');rawW=np.array([[float(x*S)for x in mm(v)]for v in V],'<f8');assert np.array_equal(rawW,np.fromfile('../grid0200/lower-canonical0200/canonical-world.f64','<f8').reshape(-1,3)[z['sourceVertexIds']])
 m={'scope':__doc__,'sourceRawAtlasSHA':H(X.tobytes()),'sourceRawFacesSHA':H(F0.tobytes()),'sourceLodSHA':proof['sha'],'files':{}}
 for k,name,A in [('sourceFloat32','rawAtlas.f64',V),('faces','faces.u32',F),('canonicalSourceMm','canonical-mm.f64',rawmm),('canonicalSourceWorld','canonical-world.f64',rawW),('rawVertexIds','raw-vertex-ids.bin',z['sourceVertexIds']),('rawParentIds','raw-parent-ids.bin',z['retainedFaceIds'])]:
  b=A.tobytes();(D/name).write_bytes(b);m['files'][k]={'file':name,'sha256':H(b),'dtype':str(A.dtype),'shape':A.shape}
 (D/'manifest.json').write_text(json.dumps(m,indent=2))
else:assert (D/'manifest.json').is_file()
s=Path('research/20261231-1200/partition-common-parallel1200.py').read_text().replace("P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))","P=Path('../grid0300/lower-lod-broad-next-canonical0300');M=json.load(open(P/'manifest.json'))").replace("../grid1200/partition-h","../grid0300/lower-lod-broad-next-canonical-partition-h")
s=s.replace("X64=X.astype(float)/float(S)","X64=np.fromfile(P/'canonical-mm.f64','<f8').reshape(-1,3)")
s=s.replace("src=Path('research/20261231-1000/partition16-1000.py').read_text()","src=Path('research/20261231-1000/partition16-1000.py').read_text().replace(\"P=Path('/tmp/native-lat-field0200')\",\"P=Path('../grid0300/lower-lod-broad-next-canonical0300')\").replace(\"def src(i):return tuple(Q.from_float(float(x))/S for x in X[i])\",\"def src(i):\\n a,b,c=[Q(float(x))for x in X[i]];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)\").replace(\"X64=X.astype(float)/float(S)\",\"X64=np.fromfile(P/'canonical-mm.f64','<f8').reshape(-1,3)\")")
s=s.replace("'<f4');stem='common-source-partition1200'","'<f8');stem='lower-lod-broad-next-canonical-partition0300'").replace("source=np.concatenate([X,new])","source=np.concatenate([np.fromfile(P/'canonical-world.f64','<f8').reshape(-1,3),new])")
assert 'Q(17,10)' in s
exec(compile(s,'lod-partition','exec'))
