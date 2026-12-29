"""Compare actual new chord intersections with measured exact-grid chord
deviation and a conservative necessary separation bound. A global
subdivision threshold alone cannot certify small gaps."""
from pathlib import Path
import numpy as np,json
D=Path('../../work0800/results');O=Path('../../work0830/results');R=Path('research');P=Path('/tmp/native-lat-field0200');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
F=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');G=q['faces'];B=q['positionsF32'];raw=np.r_[L,B];z=np.load(D/'localarap-risk-revert-40800.npz');raw[z['index']]=z['position'];Y=raw.astype(float)/S;ff=np.r_[F,G+len(L)];labs=np.r_[lab,np.full(len(B),10)];parts={str(k):np.flatnonzero((labs[ff]==k).all(1))for k in [0,7,8,9,10]};diag=np.load(O/'ambient-subdivision-face-diagnostics0830.npz')['diagnostics']
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('tri=vtk')],'source SAT helper','exec'))
j=json.load(open(O/'ambient-subdivision0830.json'));rows=[]
for p in j['rows']:
 i,k=p['pair'];src=p['source']
 if src=='lat-serr':a,b=i,k+len(F)
 elif src.startswith('self-'):a,b=parts[src[5:]][[i,k]]
 else:
  n,m=src.split('-')[1:];a,b=parts[n][i],parts[m][k]
 gap=float(sat(Y[ff[a]][None],Y[ff[b]][None])[0]);de=diag[[a,b],0];rows.append({'source':src,'pair':[i,k],'globalFaces':[int(a),int(b)],'priorSATGapMm':gap,'ambientLowerGapMm':max(gap*.8,0),'firstChordMaxMm':float(de[0]),'secondChordMaxMm':float(de[1]),'combinedChordMaxMm':float(de.sum())})
out={'scope':__doc__,'rows':rows,'allNewPairs':len(rows),'thresholdCoverage':[{'thresholdMm':t,'pairsWithAtLeastOneFaceAbove':sum(max(r['firstChordMaxMm'],r['secondChordMaxMm'])>t for r in rows),'pairsWithBothAbove':sum(min(r['firstChordMaxMm'],r['secondChordMaxMm'])>t for r in rows)}for t in [.005,.01,.02,.05,.1,.2,.3]],'minMaxErrorAcrossNewPairsMm':min(max(r['firstChordMaxMm'],r['secondChordMaxMm'])for r in rows),'releaseReady':False}
(O/'ambient-chord-risk0830.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items()if k!='rows'},indent=2))
