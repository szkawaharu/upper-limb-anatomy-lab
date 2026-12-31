"""Independent exact source-conforming child mapping of full common chart.
Requires exact material and exact global monotonicity certificate. Original
source vertex and true owner IDs unchanged. Actual split decoded rounding,
full contact and actual rendering are separate qualification gates."""
from pathlib import Path
import sys,json,hashlib,numpy as np
mode,label,h,phase=sys.argv[1:];D=Path('research/20261231-1000');W=Path('../grid1200');target=W/(label+'-part');target.mkdir(exist_ok=True);part=W/f'partition-h{h}-p{phase}';H=lambda b:hashlib.sha256(b).hexdigest()
file=W/(label+'.npz');z=np.load(file);q=json.load(open(W/(label+'.json')));mt=json.load(open(W/(label+'-exact-material.json')));mo=json.load(open(W/(label+'-exact-monotone.json')));assert mt['allPassed'] and mo['allPassed'] and H(file.read_bytes())==q['fileSHA']==mt['fileSHA']==mo['fileSHA'];assert mt['fieldSHA']==mo['fieldSHA']==q['fieldSHA']
if mode=='slide':assert q['guardedProximityPass']
pos=z['position'].astype('<f4');pbytes=pos.tobytes();assert H(pbytes)==q['positionSHA'];(target/'combined.f32').write_bytes(pbytes)
selection={'fields':[{'group':0,'file':str(file.resolve()),'fileSHA':q['fileSHA'],'fieldSHA':q['fieldSHA'],'materialReceipt':str((W/(label+'-exact-material.json')).resolve())}],'combinedPositionSHA':H(pbytes)}
s=(D/'evaluate-partition1000.py').read_text()
s=s.replace("O=R/f'part90-{m}'","O=target").replace("B=R/'partition16'","B=part")
s=s.replace("component-source-partition16-1000","common-source-partition1200")
# Keep original source atlas and topology; use a single shared map.
s=s.replace("grp=np.where(labels==9,0,labels)","grp=np.zeros_like(labels)")
assert "grp=np.zeros_like(labels)" in s
s=s.replace("chosen=next(q for q in json.load(open(D/'selected90-component-material1000.json'))['rows']if q['mode']==m)","chosen=selection")
s=s.replace("orig=(R/f'combined90-{m}.f32').read_bytes()","orig=(target/'combined.f32').read_bytes()")
assert "chosen=selection" in s and "combined.f32" in s
sys.argv=[sys.argv[0],mode];exec(compile(s,'common-source-independent-evaluator','exec'),{'target':target,'part':part,'selection':selection})
