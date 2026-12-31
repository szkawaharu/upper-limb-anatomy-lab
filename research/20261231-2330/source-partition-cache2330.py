"""Reconstructible source-only H6 partition cache. Verify every source
and exact partition identity against durable prior records before use.
Temporary CI artifact only; no candidate or release authorization."""
from pathlib import Path
import sys,hashlib,json,gzip,shutil,numpy as np
D=Path('../grid1400');names=['shared-midpost-canonical2100','shared-midpost-canonical-partition-h6-p000'];H=lambda b:hashlib.sha256(b).hexdigest();Q=Path('research/20261231-2100/shared-midpost-canonical-partition2100.json')
files=[names[0]+'/'+x for x in ['manifest.json','rawAtlas.f64','faces.u32','canonical-mm.f64','canonical-world.f64']]+[names[1]+'/shared-midpost-canonical-partition2100'+x for x in ['.json','.npz','-exact.json.gz']]
def verify(root):
 p=root/names[1];q=json.load(open(p/'shared-midpost-canonical-partition2100.json'));old=json.load(open(Q));keys=['sourceSHA','sourceFacesSHA','facesSHA','parentsSHA','tetSHA','exactCoordinatesGzipSHA','exactCoordinatesDecodedSHA','arraySHA'];assert all(q[k]==old[k]for k in keys);assert q['exactAreaConservedAllNondegenerateCutParents']and q['closedEdgeIncidence2']
 m=json.load(open(root/names[0]/'manifest.json'));a=root/names[0]
 for v in m['files'].values():assert H((a/v['file']).read_bytes())==v['sha256']
 assert H((a/'rawAtlas.f64').read_bytes())==q['sourceSHA']and H((a/'faces.u32').read_bytes())==q['sourceFacesSHA']
 f=p/'shared-midpost-canonical-partition2100.npz';b=p/'shared-midpost-canonical-partition2100-exact.json.gz';assert H(f.read_bytes())==q['arraySHA'] and H(b.read_bytes())==q['exactCoordinatesGzipSHA']and H(gzip.decompress(b.read_bytes()))==q['exactCoordinatesDecodedSHA'];z=np.load(f)
 for k,h in [('faces','facesSHA'),('parent','parentsSHA'),('tet','tetSHA')]:assert H(z[k].tobytes())==q[h]
 assert len(z['faces'])==q['childFaces'] and len(z['source'])==q['sourceVertices']+q['newVertices']
 return {k:q[k]for k in keys}
mode=sys.argv[1];C=Path(sys.argv[2]);assert mode in ['pack','restore']
if mode=='pack':
 proof=verify(D)
 for f in files:
  p=C/f;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(D/f,p)
 q=dict(scope=__doc__,sourceProof=proof,files=[dict(path=f,bytes=(C/f).stat().st_size,sha256=H((C/f).read_bytes()))for f in files],releaseReady=False);(C/'cache-manifest.json').write_text(json.dumps(q,indent=2))
 assert verify(C)==proof;print('source-only cache verified',sum(x['bytes']for x in q['files']))
else:
 q=json.load(open(C/'cache-manifest.json'));assert [a['path']for a in q['files']]==files
 for a in q['files']:
  p=C/a['path'];assert p.stat().st_size==a['bytes'] and H(p.read_bytes())==a['sha256']
 proof=verify(C);assert proof==q['sourceProof']
 for f in files:
  p=D/f;p.parent.mkdir(parents=True,exist_ok=True)
  if p.exists():
   if p.read_bytes()!=(C/f).read_bytes():
    # A freshly regenerated partition receipt may differ only in elapsed
    # seconds. Never ignore any geometry/identity or other metadata mismatch.
    assert f.endswith('/shared-midpost-canonical-partition2100.json')
    a=json.loads(p.read_bytes());b=json.loads((C/f).read_bytes())
    a.pop('seconds',None);b.pop('seconds',None);assert a==b
  else:shutil.copyfile(C/f,p)
 assert verify(D)==proof;print('exact source cache restored; material/owners/actual must still be checked')
