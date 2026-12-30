"""Fixed-pose linear surface interpolation: conservative swept source
separation for previously separated affected pairs against all17 muscles
and 82 bones. Not actual nonlinear angular continuity or local material."""
from pathlib import Path
import numpy as np,json,subprocess,sys,re
D=Path('work0330');O=Path('work0830/results');L=O/'lift';P=Path('/tmp/gh-composite-stock0830');B=Path('work0700/results/shoulder-rig-bones');T=Path('work0800/results/gh-torso');tag=sys.argv[1];mid='v60DeltMid';W=O/'guard-final'/f'swept-{tag}';W.mkdir(exist_ok=True);src=L/f'{mid}-groupLift.f32';dst=O/'guard-final'/f'{tag}.f32';mf=L/f'{mid}-faces.u32';raw=['v60DeltAnt','v60DeltMid','v60DeltPost'];parts={}
for q in json.load(open(P/'receipt.json'))['source']:
 k=q['id']
 if k in raw:parts[k]=(L/f'{k}-groupLift.f32',L/f'{k}-faces.u32')
 else:parts[k]=(P/f'{k}-p90-a135-ax0-compositeSelected.f32',P/'reference'/f'{k}-faces.bin')
for k in ['clavicle','humerus','scapula']:parts[k]=(L/'contacts-groupLift'/f'{k}.f32',B/f'{k}-faces.u32')
man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',(D/'repo/index.html').read_text()).group(1))
for q in man:
 k=q['id'];parts[k]=(T/f'{k}.f32',T/f'{k}.u32')
assert len(parts)==99
b={}
for q in json.load(open(L/'contacts-groupLift'/'receipt.json'))['rows']:
 a,c=q['pair']
 if a==mid:b[c]=[(i,j)for i,j,_,_ in q['hits']]
 elif c==mid:b[a]=[(j,i)for i,j,_,_ in q['hits']]
out=[]
for k,(v,f) in parts.items():
 old=W/f'{k}-old.u32';np.array(b.get(k,[]),dtype='<u4').reshape(-1,2).tofile(old);p=W/f'{k}-unresolved.u32';args=['work0830/swept-contact0830',str(src),str(dst),str(mf)]+(['self',str(p),str(old)]if k==mid else [str(v),str(v),str(f),str(p),str(old)])
 r=json.loads(subprocess.check_output(args,text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2).tolist();assert len(pairs)==r['exactCandidates'];row={'part':k,**r,'unresolvedPairs':pairs};out.append(row)
 if r['projectionCertifiedSeparated']or r['exactCandidates']:print(k,r['projectionCertifiedSeparated'],r['exactCandidates'],flush=True)
(W/'receipt.json').write_text(json.dumps({'scope':__doc__,'parts':99,'rows':out,'releaseReady':False},separators=(',',':')));print('TOTAL',sum(r['projectionCertifiedSeparated']for r in out),sum(r['exactCandidates']for r in out),flush=True)
