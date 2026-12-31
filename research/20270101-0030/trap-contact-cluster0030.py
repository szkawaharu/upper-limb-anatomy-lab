"""Current actual split trapezius pair witnesses and SAT separation-axis
gap screening, no volume penetration or attachment claim. Identify
which exact child contacts directly use raw owner vertices."""
from pathlib import Path
import json,gzip,numpy as np
D=Path('../grid1400');G=Path('../grid0030');P=G/'actual-split-trap-contact';S=.00555
q=json.load(gzip.open(P/'fixed-common-trap--v59TrapUpper--v59TrapMiddle-ledger.json.gz'));assert q['newSourceSeparatedParentPairs']==len(q['witnesses'])
U=np.fromfile(P/'v59TrapUpper-decoded.bin','<f8').reshape(-1,3)/S;UF=np.fromfile(P/'v59TrapUpper-faces.bin','<u4').reshape(-1,3);M=np.fromfile(P/'v59TrapMiddle-decoded.bin','<f8').reshape(-1,3)/S;MF=np.fromfile(P/'v59TrapMiddle-faces.bin','<u4').reshape(-1,3)
us=np.load('../grid1800/upper132-local-h6-1800-source1800/source.npz')['sourceMm'];ur=np.fromfile(D/'trap/trap-owner.u8','u1');mid0=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);r=np.load(D/'middle-canonical-partition-h4-p000/middle-canonical-partition1430.npz');old=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3)
# Exact parent raw source region for middle; child source positions not needed.
MP=np.fromfile(P/'v59TrapMiddle-original-faces.bin','<u4').reshape(-1,3)
R=Path('/tmp/stock-midpoint0030');sr=json.load(open(R/'receipt.json'));w0=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/w0['files']['weights']['name'],'<f4');p=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');mr=w[p]==1
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
rows=[]
for a in q['witnesses']:
 i,j=a['childA'],a['childB'];u,v=UF[i],MF[j];g,ax=sat(U[u],M[v]);rows.append(dict(parentA=a['parentA'],parentB=a['parentB'],childA=i,childB=j,axisGapMm=g,axis=ax.tolist(),upperDirectOwnerVertices=int(sum(int(x)<len(ur)and ur[x]!=0 for x in u)),middleDirectOwnerVertices=int(sum(int(x)<len(mr)and mr[x] for x in v)),upperSourceCentroidMm=us[u].mean(0).tolist(),middleParentSourceCentroidMm=mid0[MP[a['parentB']]].mean(0).tolist(),poseMidMm=(U[u].mean(0)*.5+M[v].mean(0)*.5).tolist()))
g=np.maximum(-np.array([x['axisGapMm']for x in rows]),0);X=np.array([x['poseMidMm']for x in rows]);out=dict(scope=__doc__,pairs=len(rows),upperAnyDirectOwner=sum(x['upperDirectOwnerVertices']>0 for x in rows),middleAnyDirectOwner=sum(x['middleDirectOwnerVertices']>0 for x in rows),gapQuantilesMm=np.quantile(g,[0,.1,.25,.5,.75,.9,.95,1]).tolist(),below01mm=int((g<.1).sum()),regionPoseMm=[X.min(0).tolist(),X.max(0).tolist()],rows=rows,releaseReady=False);(G/'trap-contact-cluster0030.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));(G/'trap-contact-cluster-summary0030.json').write_text(json.dumps({k:v for k,v in out.items()if k!='rows'},indent=2));print({k:v for k,v in out.items()if k!='rows'})
