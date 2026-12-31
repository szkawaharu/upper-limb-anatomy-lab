"""Exact original-source upper trapezius pair sets before and after
geometric-only fan compaction, same compact middle and all other stock
meshes, includes nonadjacent self. No source owner reassignment."""
from pathlib import Path
import numpy as np,json,os,sys,hashlib
D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];mode=sys.argv[2];O=D/(tag+'-parts');O.mkdir(exist_ok=True)
A=D/(mode+'-part');M=D/'middle-adaptive-fancompact-1700-part';T=D/'trap'
a=json.load(open(A/'receipt.json'));m=json.load(open(M/'receipt.json'));assert a['ownerFloat32Exact']and a['edgeViolations']==a['areaViolations']==m['edgeViolations']==m['areaViolations']==0
def link(s,d):
 if d.exists():assert s.stat().st_ino==d.stat().st_ino
 else:os.link(s,d)
for n in ['decoded','faces','parents']:link(A/f'trap-{n}.bin',O/f'v59TrapUpper-{n}.bin')
link(T/'trap-rest-mm.f64',O/'v59TrapUpper-source-original.bin');link(T/'trap-faces.u32',O/'v59TrapUpper-source-faces.bin')
for n in ['decoded','faces','parents','source-original','source-faces']:link(M/f'middle-{n}.bin',O/f'v59TrapMiddle-{n}.bin')
a.update(id='v59TrapUpper',sourceUnits='mm',sourceWorldOrMmSHA=a['sourceSHA'],sourceFacesSHA=json.load(open(T/'trap-compare-manifest.json'))['facesSHA']);m.update(id='v59TrapMiddle',sourceUnits='atlas',sourceWorldOrMmSHA=m['sourceAtlasSHA'])
(O/'receipt.json').write_text(json.dumps(dict(angle=105,rows=[a,m],allShapeAndOwnersPassed=True,releaseReady=False),indent=2))
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text()
i=s.index("if __name__=='__main__':")
s=s[:i]+"""
if __name__=='__main__':
 jobs=[('v59TrapUpper',k)for k in allIds];assert len(jobs)==17
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'upper-compact-contact1730.json').write_text(json.dumps({'scope':'Exact unchanged upper source pairs, same compact middle','angle':105,'rows':rows,'new':sum(x['newSourceSeparatedParentPairs']for x in rows),'unresolved':sum(x['unresolved']for x in rows),'releaseReady':False},indent=2))
"""
exec(compile(s,'upper-compact-mixed','exec'))
