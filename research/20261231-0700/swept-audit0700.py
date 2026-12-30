"""For linear interpolation in a single actual measured pose, certify all
previously separated affected triangle pairs via conservative projection
axis across both endpoints and exact dyadic subdivision, not actual angle
trajectory or interior material volume."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys
D=Path('work0330');O=Path('work0700/results');a=int(sys.argv[1]);tag=sys.argv[2];root=Path('/tmp/stock-trap0330')if a<=90 else Path('/tmp/stock-trap-high0330')
mode='integrated'if a==135 else 'stock';base=(Path('work0600/results')if a==135 else Path('work0630/results'))/f'exact-stock-{a}-{mode}/receipt.json';b={r['pair'][1]:r['actualHits']for r in json.load(open(base))['rows']}
m=json.load(open('work0500/render-payload/moving-manifest0500.json'));mid='v60DeltMid';P=O/f'swept-{tag}-{a}';P.mkdir(exist_ok=True)
keys=[x['id']for x in json.load(open(root/'receipt.json'))['source']];assert len(keys)==17;rows=[]
for k in keys:
 G=root/'reference'/f'{k}-faces.bin';V=root/f'{k}-{a}.f32';q=next((q for q in m['rows']if q['kind']==k and q['angle']==a and 'moving'in q['modes']),None)
 if mode=='integrated'and q:
  V=Path('work0500/render-payload')/q['file'];assert hashlib.sha256(V.read_bytes()).hexdigest()==q['positionSHA']
  if k=='v59TrapUpper':G=D/'payload/trap-faces.u32'
 old=P/f'{k}-old.u32';np.asarray([r[:2]for r in b[k]],'<u4').reshape(-1,2).tofile(old)
 out=P/f'{k}-unresolved.u32';args=['work0630/swept-contact0630',str(root/f'{mid}-{a}.f32'),str(O/f'{mid}-{tag}-{a}.f32'),str(root/'reference'/f'{mid}-faces.bin')]
 if k==mid:args+=['self',str(out),str(old)]
 else:args+=[str(V),str(V),str(G),str(out),str(old)]
 r=json.loads(subprocess.check_output(args,text=True));bad=np.fromfile(out,'<u4').reshape(-1,2).tolist();assert len(bad)==r['exactCandidates'];rows.append({'muscle':k,**r,'unresolvedPairs':bad});print(tag,a,k,r,flush=True)
print('TOTAL',tag,a,sum(r['projectionCertifiedSeparated']for r in rows),sum(r['exactCandidates']for r in rows),flush=True)
(P/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'angle':a,'rows':rows,'releaseReady':False},indent=2))
