"""Source separation distribution for exact actual-contact parent witnesses.
Bounding box lower bound and min vertex-pair upper bound on triangle gap.
No claim of exact gap/clinical contact; distinguishes spatially close
source interfaces from gross relocation contacts."""
from pathlib import Path
import numpy as np,json,gzip,sys,importlib.util
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
O=Path('../grid1100');D=Path('../grid1130');labels=sys.argv[1:]
out=[]
for label in labels:
 p=O/(label+'-part')/'intergroup-witness.json.gz';x=json.load(gzip.open(p));pairs=np.asarray([r['parents']for r in x['witnesses']],int);srcA,srcB=g.X[g.F[pairs[:,0]]],g.X[g.F[pairs[:,1]]]
 gap=np.maximum(np.maximum(srcA.min(1)-srcB.max(1),srcB.min(1)-srcA.max(1)),0);lo=np.linalg.norm(gap,axis=1);hi=np.linalg.norm(srcA[:,:,None]-srcB[:,None,:],axis=3).min((1,2))
 # parent source triangle bbox and vertex separation are rigorous real-number
 # bounds in the absence of roundoff, but numerical summary only here.
 groups=np.sort(g.grp[g.F[pairs,0]],axis=1);rows=[]
 for a,b in [(0,7),(0,8),(7,8)]:
  k=(groups==[a,b]).all(1)
  rows.append({'groups':[a,b],'count':int(k.sum()),'sureSourceWithin4mm':int((k&(hi<=4)).sum()),'sourceLowerBoundOver4mm':int((k&(lo>4)).sum()),'sourceLowerBoundOver10mm':int((k&(lo>10)).sum()),'sourceLowerBoundOver20mm':int((k&(lo>20)).sum()),'medianLowerMm':float(np.median(lo[k])),'medianUpperMm':float(np.median(hi[k])),'maxLowerMm':float(lo[k].max(initial=0))})
 out.append({'label':label,'sourceSeparatedParents':len(pairs),'rows':rows})
p=D/'contact-origin1130.json';p.write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2));print(out)
