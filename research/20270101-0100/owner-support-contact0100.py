"""Which actual upper/middle contacting child points have any free nodes
under current strong source-owner support? Not permission to move pins,
nor proof all feasible displacements; local cube boundary is fixed."""
from pathlib import Path
import numpy as np,json,gzip
D=Path('../grid1400');G=Path('../grid0100');S=.00555
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
u=np.load('research/20261231-1500/trap-intermediate-132-1500.npz');lo=u['lo'];n=u['n'];h=float(u['step']);X0=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(D/'trap/trap-owner.u8','u1');j,w=weights(X0[C!=0],lo,n,h);p=np.unique(j[w>1e-12]);up=np.load('../grid1800/upper132-local-h6-1800-source1800/source.npz');U=up['sourceMm'];UF=up['faces'];uj,uw=weights(U,lo,n,h);ufree=np.any((~np.isin(uj,p))&(uw>1e-12),axis=1)
cube=np.load('../grid1800/upper132-local-h6-1800.npz');clo=cube['lo'];chi=clo+(cube['n']-1)*float(cube['step']);inCube=((U>=clo)&(U<=chi)).all(1)
tag='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2';P=D/(tag+'-part');z=np.load(D/(tag+'.npz'));M=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);MF=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);mj,mw=weights(M,z['lo'],z['n'],float(z['step']));mfree=np.any((~np.isin(mj,z['pinScapula']))&(mw>1e-12),axis=1)
a=json.load(gzip.open('research/20270101-0030/trap-split-mutual-ledger0030.json.gz'));rows=[]
for q in a['witnesses']:
 u,m=UF[q['childA']],MF[q['childB']];rows.append(dict(upperFreeVertices=int(ufree[u].sum()),upperLocalCubeVertices=int(inCube[u].sum()),middleFreeVertices=int(mfree[m].sum()),upperParent=q['parentA'],middleParent=q['parentB'],upperSourceCenterMm=U[u].mean(0).tolist(),middleSourceCenterMm=M[m].mean(0).tolist()))
out=dict(scope=__doc__,upperGlobalStep=h,upperGlobalPinnedNodes=len(p),upperLocalCube=[clo.tolist(),chi.tolist()],middleGlobalStep=float(z['step']),middlePinnedNodes=len(z['pinScapula']),pairs=len(rows),upperAllFixed=sum(x['upperFreeVertices']==0 for x in rows),upperAnyFree=sum(x['upperFreeVertices']>0 for x in rows),upperAnyInsideLocalCube=sum(x['upperLocalCubeVertices']>0 for x in rows),middleAllFixed=sum(x['middleFreeVertices']==0 for x in rows),middleAnyFree=sum(x['middleFreeVertices']>0 for x in rows),releaseReady=False);(G/'owner-support-contact0100.json').write_text(json.dumps(dict(**out,rows=rows),indent=2));print(out)
