"""Research sampled local H6 correction along measured right upper
elevation PCHIP H24 source-owner trajectory. Smooth onset ramps and
unchanged correction above132. Fixed boundary and all original owner
supports preserved. 0.5-degree / measured onset dense local rib screen,
0.125-degree local numerical material checks. Not full bone/other
muscle/actual continuous motion or physical-device acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,time,importlib.util,sys
from scipy.spatial import cKDTree
import vtk
from vtk.util.numpy_support import vtk_to_numpy
s=Path('research/20261231-1500/trap-owner-continuous1500.py').read_text();exec(compile(s[:s.index('rows=[];summary=[];worst={}')],'trajectory-prep','exec'))
rig=json.load(open(D/'rig-dense-eighth1500.json'));assert len(rig['rows'])==1369
G=Path('../grid1800');L=np.load(G/'upper132-local-h6-1800-bonecontact1800.npz');base132=np.load(P/'trap-intermediate-132-1500.npz');localnode=np.indices(tuple(L['n'])).reshape(3,-1).T*6+L['lo'];jL,wL=weights(localnode,lo,n,h);delta=L['field']-L['base'];assert np.all(delta[L['fixed']]==0);iaL,ibL=tetra_edges(L['n']);knots=[np.load(P/f'trap-sampled-{a}.npz')for a in angles[:4]]+[prior,prior];fields=np.array([k['field']for k in knots]);lifts=[lift(poses[a])for a in angles];residual=fields[:,free]-np.array(lifts)[:,free];pc=PchipInterpolator(angles,residual,axis=0)
# Local shape point sample: exact hybrid source vertices, edges and
# face centers within a conservative 4 mm neighborhood of original
# 132 adverse ribs witnesses. Not entire hybrid surface across poses.
Q=np.load(G/'upper132-local-h6-1800-source1800/source.npz');XF=Q['sourceMm'];F=Q['faces'][Q['levels']==6];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);D0=np.unique(np.r_[XF[np.unique(F)],XF[E].mean(1),XF[F].mean(1)],axis=0);W=np.r_[np.load(G/'dense-upper132-R1-original.npz')['sourceMm'],np.load(G/'dense-upper132-R2-original.npz')['sourceMm']];d=cKDTree(W).query(D0,distance_upper_bound=4.)[0];Xq=np.unique(np.r_[D0[d<4.],W],axis=0);jQ,wQ=weights(Xq,L['lo'],L['n'],6)
raw=np.fromfile(P/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(P/'trap/trap-owner.u8','u1');owners=L['ownerIds'];jp,wp=weights(raw[owners],L['lo'],L['n'],6)
assert np.all(np.isin(jp[wp>0],L['fixed']))
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};import re
html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={x['id']:x['file']for x in mm}
M={};R0={}
for k in ['R1','R2']:
 p=Path('/tmp/atlas0530')/bones[k];assert H(p.read_bytes())==idx[bones[k][:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=r.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);M[k]=nd.Mesh(v,f);R0[k]=np.maximum(-M[k].query(Xq,threads=2)[0],0)
print('local rib sample points',len(Xq),flush=True)
def amp(a,start):
 t=float(np.clip((a-start)/(132-start),0,1));return t*t*(3-2*t)
rows=[];boneRows=[];maxAnchor=0;names=['base','ramp120','ramp122','ramp124'];ts=time.time()
for x in rig['rows']:
 a=x['angle'];b=x['bones'];v=lift(b);v[free]+=pc(a)
 localBase=np.einsum('ij,ijk->ik',wL,v[jL]);A=J(v,ia,ib,h);T0=Rotation.from_rotvec(.5*Rotation.from_quat(b['clavicle']['q']).as_rotvec()).as_matrix()
 if a==132:maxAnchor=float(np.max(np.abs(v-base132['field'])))
 if a<119 or a>171:continue
 geo={};isbone=(a*2==round(a*2))or a in [124.625,124.75,124.875,125.125]
 for mode,start in zip(names,[None,120,122,124]):
  f=0 if start is None else amp(a,start);y=localBase+delta*f;assert np.array_equal(y[L['fixed']],localBase[L['fixed']]);M0=J(y,iaL,ibL,6);q=met(M0);Z=T0.T@M0;ev=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()))
  # Numeric high ownership relative to original global map, not a
  # substitute for exact owner equations (fixed fine supports are exact).
  origJ,origW=weights(raw[owners],lo,n,h);orig=np.einsum('ij,ijk->ik',origW,v[origJ]);cand=np.einsum('ij,ijk->ik',wp,y[jp]);ownerMismatch=int(np.any((orig*S).astype('<f4')!=(cand*S).astype('<f4'),axis=1).sum());q.update(ownerF32Mismatch=ownerMismatch,amplitude=f);geo[mode]=q
  if isbone:
   points=np.einsum('ij,ijk->ik',wQ,y[jQ]);rr={}
   for k in M:
    # actual rib is stationary in measured rig; assert no rigid transform.
    assert k not in b
    d,_,_,flag,_=M[k].query(points,threads=2);dep=np.maximum(-d,0)-R0[k];rr[k]=dict(bad=int((dep>.1).sum()),unresolved=int(((flag!=0)&(np.abs(d)>1e-6)).sum()),maxExtraMm=float(dep.max(initial=0)))
   boneRows.append(dict(angle=a,mode=mode,rows=rr))
 rows.append(dict(angle=a,models=geo))
 if isbone and a%5==0:print('angle',a,[[(k,boneRows[-4+i]['rows'][k]['bad'])for k in M]for i in range(4)],'seconds',round(time.time()-ts,1),flush=True)
for m in M.values():m.close()
summary={}
for mode in names:
 a=[r['models'][mode]for r in rows];b=[r for r in boneRows if r['mode']==mode];summary[mode]=dict(shapeFailPoses=sum(bool(r['badTets']or r['monoBad'])for r in a),ownerMismatchPoses=sum(r['ownerF32Mismatch']!=0 for r in a),minPlaneArea=min(q['minPlaneArea']for q in a),minSingular=min(q['minSingular']for q in a),ribBadPoses=sum(any(z['bad'] for z in r['rows'].values())for r in b),maxRibExtraMm=max(z['maxExtraMm']for r in b for z in r['rows'].values()),ribAdverseSampleTotal=sum(z['bad']for r in b for z in r['rows'].values()))
out=dict(scope=__doc__,rows=rows,boneRows=boneRows,summary=summary,sourceSampleCount=len(Xq),testedMaterialPoses=len(rows),testedRibPoses=len(boneRows)//len(names),max132GlobalFieldDifferenceMm=maxAnchor,seconds=time.time()-ts,releaseReady=False);(G/'upper-h6-trajectory-screen1800.json').write_text(json.dumps(out,separators=(',',':')));print(summary,flush=True)
