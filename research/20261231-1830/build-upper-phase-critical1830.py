"""Exact parent and nested local field snapshot at a measured eighth-degree
rig. Preserve original parent/source owner support and rational H6
boundary. This is a finite snapshot, not continuous release."""
from pathlib import Path
import sys
from fractions import Fraction as Q0
s=Path('research/20261231-1800/upper-h6-trajectory-screen1800.py').read_text();exec(compile(s[:s.index('rows=[];boneRows=[];maxAnchor=0;names=')],'critical-prep','exec'))
for mm in M.values():mm.close()
z125=np.load(G/'upper125-local-h6-transfer1800.npz');fix125=np.load(G/'upper125-local-h6-transfer1800-onsetfix1800.npz');extra=fix125['field']-z125['field'];assert np.all(extra[L['fixed']]==0)
bp=PchipInterpolator([122.5,125,126.5,128.5,130.5,132],[0,1,1.5,1,0,0]);rp=PchipInterpolator([130,130.375,130.625,130.875,131.125,131.375,131.625,132],[0,.012,.024,.03,.022,.012,.004,0])
a=float(sys.argv[1]);tag=str(a).replace('.','p');r=next(r for r in rig['rows']if r['angle']==a);b=r['bones'];Y=lift(b);Y[free]+=pc(a);T0=Rotation.from_rotvec(.5*Rotation.from_quat(b['clavicle']['q']).as_rotvec()).as_matrix();m0,err,_=exact_owner(Y,b);assert m0==0
parent='upper-phase-parent-'+tag+'-1830';local='upper-phase-h6-'+tag+'-1830'
np.savez_compressed(P/(parent+'.npz'),lo=lo,n=n,step=h,field=Y,referenceRotation=T0,pinTrunk=pa,pinClavicle=pb)
# Exact dyadic coarse interpolation. Float rounding only for local
# coefficient representation, rational base retained independently.
tw=np.rint(wL*4).astype(int);assert np.array_equal(tw,wL*4)
vals=[[Q0(float(v))for v in r]for r in Y]
rbase=[[sum(Q0(int(tw[i,k]),4)*vals[jL[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(localnode))]
Z=np.array([[float(t)for t in z]for z in rbase]);a0=np.clip((a-120)/(132-120),0,1);amp0=a0*a0*(3-2*a0);f=amp0+(float(rp(a))if 130<=a<=132 else 0);c=float(bp(a))if 122.5<=a<=132 else 0
C0=Z+delta*f+extra*c;C0[L['fixed']]=Z[L['fixed']];assert np.array_equal(C0[L['fixed']],Z[L['fixed']])
q={k:L[k]for k in ['lo','n','step','fixed','free','ownerIds']};np.savez_compressed(G/(local+'.npz'),field=C0,base=Z,referenceRotation=T0,**q)
(G/(local+'-base-rational.json')).write_text(json.dumps([[str(v)for v in row]for row in rbase],separators=(',',':')))
print(parent,local,err,f,c,flush=True)
