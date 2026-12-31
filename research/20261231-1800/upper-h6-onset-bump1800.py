"""Research phase-local additive correction: 125 bone-cleared local
delta blended into the 132-derived ramp. Compare smooth C1 PCHIP bump
amplitudes over 123-132 degrees and an optional rib2 amplitude lobe.
Dense numerical sampled local material, owner, rib point screen only."""
from pathlib import Path
s=Path('research/20261231-1800/upper-h6-trajectory-screen1800.py').read_text()
p=s[:s.index('rows=[];boneRows=[];maxAnchor=0;names=')];exec(compile(p,'upper-h6-bump-prep','exec'))
z125=np.load(G/'upper125-local-h6-transfer1800.npz');fix125=np.load(G/'upper125-local-h6-transfer1800-onsetfix1800.npz');extra125=fix125['field']-z125['field'];assert np.all(extra125[L['fixed']]==0)
from scipy.interpolate import PchipInterpolator
curves={}
for scale in [1.5,2.,2.5,3.]:
 curves[f'bump{scale:g}']=PchipInterpolator([122.5,125,126.5,128.5,130.5,132],[0,1,scale,1,0,0])
r2=PchipInterpolator([129,130,130.5,131,132],[0,0,.04,.06,0]);r2plus=PchipInterpolator([129,130,130.5,131,132],[0,0,.07,.10,0])
names=['ramp120']+list(curves)+['bump2-rib2','bump2.5-rib2plus'];rows=[];boneRows=[];ts=time.time()
for x in [r for r in rig['rows']if 123<=r['angle']<=132]:
 a=x['angle'];b=x['bones'];v=lift(b);v[free]+=pc(a);localBase=np.einsum('ij,ijk->ik',wL,v[jL]);T0=Rotation.from_rotvec(.5*Rotation.from_quat(b['clavicle']['q']).as_rotvec()).as_matrix();geo={};isbone=a*4==round(a*4)or a in [124.625,124.875,125.125]
 for mode in names:
  f=amp(a,120);c=0.
  if mode in curves:c=float(curves[mode](a))
  elif mode=='bump2-rib2':c=float(curves['bump2'](a));f+=float(r2(a))if a>=129 else 0
  elif mode=='bump2.5-rib2plus':c=float(curves['bump2.5'](a));f+=float(r2plus(a))if a>=129 else 0
  y=localBase+delta*f+extra125*c;assert np.array_equal(y[L['fixed']],localBase[L['fixed']]);A=J(y,iaL,ibL,6);q=met(A);Z=T0.T@A;ev=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()))
  jo,wo=weights(raw[owners],lo,n,h);orig=np.einsum('ij,ijk->ik',wo,v[jo]);cand=np.einsum('ij,ijk->ik',wp,y[jp]);q.update(ownerF32Mismatch=int(np.any((orig*S).astype('<f4')!=(cand*S).astype('<f4'),axis=1).sum()),amplitude=f,bump=c);geo[mode]=q
  if isbone:
   points=np.einsum('ij,ijk->ik',wQ,y[jQ]);rr={}
   for k in M:
    assert k not in b;d,_,_,flag,_=M[k].query(points,threads=2);dep=np.maximum(-d,0)-R0[k];rr[k]=dict(bad=int((dep>.1).sum()),unresolved=int(((flag!=0)&(np.abs(d)>1e-6)).sum()),maxExtraMm=float(dep.max(initial=0)))
   boneRows.append(dict(angle=a,mode=mode,rows=rr))
 rows.append(dict(angle=a,models=geo))
 if isbone and a%1==0:print('angle',a,[(b['mode'],sum(x['bad']for x in b['rows'].values()))for b in boneRows[-len(names):]],flush=True)
for m in M.values():m.close()
summary={}
for mode in names:
 a=[r['models'][mode]for r in rows];b=[r for r in boneRows if r['mode']==mode];summary[mode]=dict(shapeFailPoses=sum(bool(r['badTets']or r['monoBad'])for r in a),ownerMismatchPoses=sum(r['ownerF32Mismatch']!=0 for r in a),minPlaneArea=min(q['minPlaneArea']for q in a),ribBadPoses=sum(any(z['bad']for z in r['rows'].values())for r in b),maxRibExtraMm=max(z['maxExtraMm']for r in b for z in r['rows'].values()),ribAdverseSampleTotal=sum(z['bad']for r in b for z in r['rows'].values()))
out=dict(scope=__doc__,rows=rows,boneRows=boneRows,summary=summary,sourceSampleCount=len(Xq),testedMaterialPoses=len(rows),testedRibPoses=len(boneRows)//len(names),seconds=time.time()-ts,releaseReady=False);(G/'upper-h6-onset-bump1800.json').write_text(json.dumps(out,separators=(',',':')));print(summary,flush=True)
