"""Build a native display comparison solely from the exact certified full and
source-conforming sparse upper trapezius meshes at measured 135 degrees."""
from pathlib import Path
import hashlib,json,numpy as np
R=Path('research/20270101-0930');D=Path('../grid0930');O=Path('../grid1000/sparse-payload');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(R/'lip-payload-manifest0930.json'));old=json.load(open(D/'lip-payload/manifest.json'));assert old==m
full=next(r for r in m['rows'] if r['mode']=='lip100135');s=json.load(open(R/'upper-lip-sparse-source-receipt0930.json'));assert s==json.load(open(D/'upper-lip-sparse100/receipt.json'));assert s['ownerVerticesPreserved'] and s['edgeViolations']==s['areaViolations']==0
p=D/'upper-lip-sparse100';keep=(p/'retainedFullVertices.u32').read_bytes();assert H(keep)==s['retainedVertexSHA'];(O/'retained.u32').write_bytes(keep)
K=np.frombuffer(keep,'<u4');assert len(K)==s['sparseVertices'] and np.all(K[1:]>K[:-1]) and K[-1]<full['vertices']
for k,tag,sha in [('hi','hi','highSHA'),('lo','lo','lowSHA'),('f','faces','facesSHA')]:
 b=(D/'lip-payload'/full[k]).read_bytes();assert H(b)==full[sha];(O/full[k]).write_bytes(b)
 z=(p/f'trap-{tag}.bin').read_bytes();assert H(z)==s['files'][f'trap-{tag}.bin'];(O/f'sparse135-{tag}.bin').write_bytes(z)
 if tag!='faces':assert np.array_equal(np.frombuffer(b,'<f4').reshape(-1,3)[K],np.frombuffer(z,'<f4').reshape(-1,3))
a={'kind':'v59TrapUpper','mode':'sparse135','vertices':s['sparseVertices'],'faces':s['sparseFaces'],'decodedSHA':s['files']['trap-decoded.bin'],'validAngles':[135],'releaseReady':False,'hi':'sparse135-hi.bin','lo':'sparse135-lo.bin','f':'sparse135-faces.bin','highSHA':s['files']['trap-hi.bin'],'lowSHA':s['files']['trap-lo.bin'],'facesSHA':s['files']['trap-faces.bin']}
z=np.fromfile(O/a['hi'],'<f4').astype('f8')+np.fromfile(O/a['lo'],'<f4').astype('f8');assert H(z.tobytes())==a['decodedSHA']
fullZ=np.fromfile(O/full['hi'],'<f4').astype('f8')+np.fromfile(O/full['lo'],'<f4').astype('f8');assert H(fullZ.tobytes())==full['decodedSHA']
# independent area weighted normal accumulation in float64 source face order;
# verify with tolerances against browser Math.hypot and Float32 outputs.
def normals(z,F):
 z=z.reshape(-1,3);F=F.reshape(-1,3);n=np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]])
 w=np.zeros_like(z);np.add.at(w,F.ravel(),np.repeat(n,3,axis=0));L=np.linalg.norm(w,axis=1);L[L==0]=1
 return (w/L[:,None]).astype('<f4')
for row,z in ((full,fullZ),(a,z)):
 N=normals(z,np.fromfile(O/row['f'],'<u4'));N.tofile(O/(row['mode']+'-independent-normal.bin'))
result={'scope':__doc__,'rig':m['rig'],'rows':[full,a,dict(a,mode='sparse-retained135',inheritNormal=True)],'retainedFullVertexSHA':H(keep),'releaseReady':False}
result['independentNormalSHA']={r['mode']:H((O/(r['mode']+'-independent-normal.bin')).read_bytes())for r in [full,a]}
(O/'manifest.json').write_text(json.dumps(result,indent=2));print([(x['mode'],x['faces'],x['vertices'])for x in result['rows']])
Q=Path('research/20270101-1000/sparse-payload-manifest1000.json')
if Q.exists():assert json.load(open(Q))==result
