"""Exact all chart material/source child audit for newly coupled mixed group
fields. Same geometry gate and owner encoding as previous mixed evaluator."""
from pathlib import Path
import sys,json,subprocess,hashlib,numpy as np
mode,label,h,phase=sys.argv[1:];D=Path('research/20261231-1000');R=Path('../grid1000');W=Path('../grid1100');target=W/(label+'-part');target.mkdir(exist_ok=True);mixed=W/f'mixed-h{h}-p{phase}';H=lambda b:hashlib.sha256(b).hexdigest()
rep=json.load(open(W/(label+'.json')));assert rep['mode']==mode and rep['best']['materialBad']==0 and rep['best']['slideFailures']==0
fields=[]
for r in rep['files']:
 p=W/r['file'];assert H(p.read_bytes())==r['sha'];subprocess.run(['python',str(D/'exact-grid-occupied1000.py'),str(p)],check=True);q=p.with_name(p.stem+'-exact-material.json');e=json.load(open(q));assert e['allPassed'] and e['fieldSHA']==r['fieldSHA'];fields.append({'group':r['group'],'file':str(p.resolve()),'fileSHA':r['sha'],'fieldSHA':r['fieldSHA'],'materialReceipt':str(q.resolve())})
b=(W/(label+'.f32')).read_bytes();assert H(b)==rep['combinedSHA'];(target/'combined.f32').write_bytes(b);selection={'fields':fields,'combinedPositionSHA':H(b)}
# evaluate-mixed generates exact evaluator after its preparation. Reuse
# everything from the source-bound evaluator definition, not local paths.
src=Path('research/20261231-1100/evaluate-mixed1100.py').read_text();src=src[src.index("src=(D/'evaluate-partition1000.py')"):]
exec(compile(src,'independent-joint-mixed-evaluator','exec'),{'D':D,'mode':mode,'out':target,'M':mixed,'selection':selection,'sys':sys})
