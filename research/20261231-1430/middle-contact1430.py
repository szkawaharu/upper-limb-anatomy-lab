"""Only new middle-trap candidate pairs, with exact unchanged 60-degree
upper trapezius and all other stock muscles. Avoid duplicating already
audited upper-only pairs. Source-bound hard links are local scratch."""
from pathlib import Path
import json,os,sys
D=Path('../grid1400');tag=sys.argv[1];O=D/(tag+'-parts');O.mkdir(exist_ok=True);M=D/(tag+'-part');U=D/'trap-sampled-60-part';T=D/'trap';q=json.load(open(M/'receipt.json'));u=json.load(open(U/'receipt.json'));assert q['edgeViolations']==q['areaViolations']==0 and q['ownerFloat32Exact']and u['edgeViolations']==u['areaViolations']==0 and u['ownerFloat32Exact']
def link(src,dst):
 if dst.exists():assert src.stat().st_ino==dst.stat().st_ino
 else:os.link(src,dst)
for n in ['decoded','faces','parents','source-original','source-faces']:
 link(M/f'middle-{n}.bin',O/f'v59TrapMiddle-{n}.bin')
for n in ['decoded','faces','parents']:link(U/f'trap-{n}.bin',O/f'v59TrapUpper-{n}.bin')
link(T/'trap-rest-mm.f64',O/'v59TrapUpper-source-original.bin');link(T/'trap-faces.u32',O/'v59TrapUpper-source-faces.bin')
q['id']='v59TrapMiddle';q['sourceUnits']='atlas';q['sourceWorldOrMmSHA']=q['sourceAtlasSHA'];u['id']='v59TrapUpper';u['sourceUnits']='mm';u['sourceWorldOrMmSHA']=u['sourceSHA'];u['sourceFacesSHA']=json.load(open(T/'trap-compare-manifest.json'))['facesSHA']
(O/'receipt.json').write_text(json.dumps({'angle':60,'rows':[q,u],'allShapeAndOwnersPassed':True,'releaseReady':False},indent=2))
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text()
i=s.index("if __name__=='__main__':")
s=s[:i]+"""
if __name__=='__main__':
 jobs=[('v59TrapMiddle',k)for k in allIds];assert len(jobs)==17
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'middle-contact-receipt1430.json').write_text(json.dumps({'scope':__doc__,'angle':60,'rows':rows,'new':sum(x['newSourceSeparatedParentPairs']for x in rows),'unresolved':sum(x['unresolved']for x in rows),'releaseReady':False},indent=2))
"""
exec(compile(s,'middle-exact-contact','exec'))
