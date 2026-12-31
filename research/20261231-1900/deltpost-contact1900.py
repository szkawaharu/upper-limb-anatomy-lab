"""Exact source-separated posterior deltoid parent pairs against the
same checked upper/middle (native) and all other stock muscles.
All original posterior raw source faces retained; no clinical or release."""
from pathlib import Path
import sys,os,json
D=Path('../grid1400');angle=int(sys.argv.pop(1));tag=sys.argv[1];O=D/(tag+'-parts');O.mkdir(exist_ok=True);T=D/'trap'
U=D/'upper135-local-h6-transfer1800-part';M=D/'middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-part';P=D/(tag+'-part')
def link(s,d):
 if d.exists():assert s.stat().st_ino==d.stat().st_ino
 else:os.link(s,d)
rs=[]
for C,k,prefix,unit in [(P,'v60DeltPost','deltpost','atlas'),(M,'v59TrapMiddle','middle','atlas'),(U,'v59TrapUpper','trap','mm')]:
 r=json.load(open(C/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 for n in ['decoded','faces','parents']:link(C/f'{prefix}-{n}.bin',O/f'{k}-{n}.bin')
 if unit=='atlas':
  for n in ['source-original','source-faces']:link(C/f'{prefix}-{n}.bin',O/f'{k}-{n}.bin')
  r.update(id=k,sourceUnits=unit,sourceWorldOrMmSHA=r['sourceAtlasSHA'])
 else:
  link(T/'trap-rest-mm.f64',O/f'{k}-source-original.bin');link(T/'trap-faces.u32',O/f'{k}-source-faces.bin');r.update(id=k,sourceUnits=unit,sourceWorldOrMmSHA=r['sourceSHA'])
 rs.append(r)
(O/'receipt.json').write_text(json.dumps(dict(angle=angle,rows=rs,allShapeAndOwnersPassed=True,releaseReady=False),indent=2))
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text();s=s[:s.index("if __name__=='__main__':")]+"""
if __name__=='__main__':
 jobs=[('v60DeltPost',k)for k in allIds];assert len(jobs)==17
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'deltpost-contact1900.json').write_text(json.dumps(dict(scope=__doc__,angle=meta['angle'],rows=rows,new=sum(x['newSourceSeparatedParentPairs']for x in rows),unresolved=sum(x['unresolved']for x in rows),releaseReady=False),indent=2))
"""
exec(compile(s,'deltpost-contact','exec'))
