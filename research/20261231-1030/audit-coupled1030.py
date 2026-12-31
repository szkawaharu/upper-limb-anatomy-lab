"""Independently recheck exact material, true owner pins and source-conforming
geometry for a new coupled chart candidate with the existing exact evaluator.
Do not audit contact-rejected candidates as accepted release geometry."""
from pathlib import Path
import sys,json,hashlib,subprocess,os
D=Path('../grid1000');O=D/'coupled1030';P=Path('research/20261231-1000');label=sys.argv[1];J=O/(label+'.json');a=json.load(open(J));assert a['best']['materialBad']==0
H=lambda b:hashlib.sha256(b).hexdigest()
r0=next(q for q in json.load(open(P/'selected90-component-material1000.json'))['rows'] if q['mode']==a['mode']);r={**r0,'fields':[],'combinedPositionSHA':a['combinedSHA']}
for f in a['files']:
 p=O/f['file'];assert H(p.read_bytes())==f['sha']
 subprocess.run(['python',str(P/'exact-grid-occupied1000.py'),str(p)],check=True)
 q0=p.with_name(p.stem+'-exact-material.json');q=json.load(open(q0));assert q['allPassed'] and q['fieldSHA']==f['fieldSHA']
 r['fields'].append({'group':f['group'],'fieldSHA':f['fieldSHA'],'fileSHA':f['sha'],'file':'coupled1030/'+p.name,'materialReceipt':'coupled1030/'+q0.name})
out=O/(label+'-selection.json');out.write_text(json.dumps({'rows':[r]},indent=2))
src=(P/'evaluate-partition1000.py').read_text()
src=src.replace("O=R/f'part90-{m}'","O=R/'coupled1030'/f'{label}-part'")
src=src.replace("D/'selected90-component-material1000.json'","selection")
src=src.replace("R/f'combined90-{m}.f32'","R/'coupled1030'/(label+'.f32')")
sys.argv=[sys.argv[0],a['mode']];exec(compile(src,'independent-partition1000','exec'),{'label':label,'selection':out})
