"""Exact source-separated parent pair sets of two simultaneously
displayed high-angle trapezius charts versus each other and unchanged
stock muscles. Same source ids, no new source or attachment assumption.
Use two endpoint comparisons, not continuous acceptance."""
from pathlib import Path
import json,os,sys,hashlib,numpy as np
D=Path('../grid1400');tag=sys.argv[1];angle=int(sys.argv[2]);u=sys.argv[3];m=sys.argv[4];O=D/(tag+'-parts');O.mkdir(exist_ok=True)
for kind,mode,k in [('trap',u,'v59TrapUpper'),('middle',m,'v59TrapMiddle')]:
 P=D/(mode+'-part');r=json.load(open(P/'receipt.json'));assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0
 def link(s,d):
  if d.exists():assert s.stat().st_ino==d.stat().st_ino
  else:os.link(s,d)
 for n in ['decoded','faces','parents']:link(P/f'{kind}-{n}.bin',O/f'{k}-{n}.bin')
 if kind=='trap':
  T=D/'trap';link(T/'trap-rest-mm.f64',O/f'{k}-source-original.bin');link(T/'trap-faces.u32',O/f'{k}-source-faces.bin');u0=dict(**r,id=k,sourceUnits='mm',sourceWorldOrMmSHA=r['sourceSHA'])
 else:
  for n in ['source-original','source-faces']:link(P/f'{kind}-{n}.bin',O/f'{k}-{n}.bin')
  m0=dict(**r,id=k,sourceUnits='atlas',sourceWorldOrMmSHA=r['sourceAtlasSHA'])
(O/'receipt.json').write_text(json.dumps(dict(angle=angle,rows=[u0,m0],allShapeAndOwnersPassed=True,releaseReady=False),indent=2))
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text();s=s[:s.index("if __name__=='__main__':")]+"""
if __name__=='__main__':
 jobs=[('v59TrapUpper',k)for k in allIds]+[('v59TrapMiddle',k)for k in allIds if k!='v59TrapUpper'];assert len(jobs)==33
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'dual-contact1900.json').write_text(json.dumps(dict(scope=__doc__,angle=meta['angle'],rows=rows,new=sum(x['newSourceSeparatedParentPairs'] for x in rows),unresolved=sum(x['unresolved']for x in rows),releaseReady=False),indent=2))
"""
exec(compile(s,'high-dual-contact','exec'))
