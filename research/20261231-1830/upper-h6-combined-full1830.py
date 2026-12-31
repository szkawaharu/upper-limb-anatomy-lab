"""Smooth finite-sample candidate for both onset parts. Use the
source-preserving R1 bump 1.5 and smaller measured-shape-feasible R2
amplitude lobe (no threshold relaxation). Every measured 0.125 degree
119–171 local material/owner and 17,612 rib-neighborhood points.
Still not full body, continuous proof or physical device."""
from pathlib import Path
s=Path('research/20261231-1800/upper-h6-trajectory-screen1800.py').read_text();exec(compile(s[:s.index('rows=[];boneRows=[];maxAnchor=0;names=')],'combined-phase-prep','exec'))
z125=np.load(G/'upper125-local-h6-transfer1800.npz');fix125=np.load(G/'upper125-local-h6-transfer1800-onsetfix1800.npz');extra=fix125['field']-z125['field'];assert np.all(extra[L['fixed']]==0)
from scipy.interpolate import PchipInterpolator
bp=PchipInterpolator([122.5,125,126.5,128.5,130.5,132],[0,1,1.5,1,0,0]);rp=PchipInterpolator([130,130.375,130.625,130.875,131.125,131.375,131.625,132],[0,.012,.024,.03,.022,.012,.004,0])
rows=[];ts=time.time()
for x in [r for r in rig['rows']if 119<=r['angle']<=171]:
 a=x['angle'];b=x['bones'];v=lift(b);v[free]+=pc(a);baseLocal=np.einsum('ij,ijk->ik',wL,v[jL]);f=amp(a,120)+(float(rp(a))if 130<=a<=132 else 0);c=float(bp(a))if 122.5<=a<=132 else 0;Y=baseLocal+delta*f+extra*c;assert np.array_equal(Y[L['fixed']],baseLocal[L['fixed']]);A=J(Y,iaL,ibL,6);q=met(A);T0=Rotation.from_rotvec(.5*Rotation.from_quat(b['clavicle']['q']).as_rotvec()).as_matrix();Z=T0.T@A;ev=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()))
 points=np.einsum('ij,ijk->ik',wQ,Y[jQ]);rr={}
 for k in M:
  d,_,_,flag,_=M[k].query(points,threads=2);dep=np.maximum(-d,0)-R0[k];rr[k]=dict(bad=int((dep>.1).sum()),unresolved=int(((flag!=0)&(np.abs(d)>1e-6)).sum()),maxExtraMm=float(dep.max(initial=0)))
 jo,wo=weights(raw[owners],lo,n,h);orig=np.einsum('ij,ijk->ik',wo,v[jo]);cand=np.einsum('ij,ijk->ik',wp,Y[jp]);ownerMismatch=int(np.any((orig*S).astype('<f4')!=(cand*S).astype('<f4'),axis=1).sum());fullOwnerMismatch,fullOwnerErr,_=exact_owner(v,b)
 rows.append(dict(angle=a,amplitude=f,bump=c,material=q,ownerMismatch=ownerMismatch,fullOwnerMismatch=fullOwnerMismatch,fullOwnerErrMm=fullOwnerErr,boneRows=rr))
 if a%1==0 or q['badTets'] or any(x['bad']for x in rr.values()):print(a,'shape',q['badTets'],q['monoBad'],'rib',rr,flush=True)
for m in M.values():m.close()
summary=dict(poses=len(rows),sourceRibSampleCount=len(Xq),materialFailPoses=sum(bool(r['material']['badTets']or r['material']['monoBad'])for r in rows),ownerMismatchPoses=sum(r['ownerMismatch']!=0 for r in rows),fullOwnerMismatchPoses=sum(r['fullOwnerMismatch']!=0 for r in rows),ribBadPoses=sum(any(x['bad']for x in r['boneRows'].values())for r in rows),ribAdverseTotal=sum(x['bad']for r in rows for x in r['boneRows'].values()),unresolved=sum(x['unresolved']for r in rows for x in r['boneRows'].values()),maxExtraMm=max(x['maxExtraMm']for r in rows for x in r['boneRows'].values()),minPlaneArea=min(r['material']['minPlaneArea']for r in rows),seconds=time.time()-ts)
(G/'upper-h6-combined-full1830.json').write_text(json.dumps(dict(scope=__doc__,summary=summary,rows=rows,releaseReady=False),indent=2));print(summary,flush=True)
