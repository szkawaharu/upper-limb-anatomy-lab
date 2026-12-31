"""Try the globally integrated, locally log-polar material path as a
direction from the independently checked current field, not a new seed.
Spatial rollback only where numerical material or strict bone reserve
would fail. Whole signed-depth+exact mixed/owner/source/material and
actual gates still required. The old diagnostic endpoint is not adopted."""
from pathlib import Path
import os,sys,numpy as np,json,hashlib,time
s=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text()
s=s[:s.index("tm=load('tm'")].replace("tag=seed+'-adaptive1930'","tag=seed+'-polar-rollback2030'")
if os.environ.get('POLAR_OWNER_ONLY','1')=='1':s=s.replace('fixed=np.union1d(ownerFixed,tempFixed)','fixed=ownerFixed.copy()')
# Full active displacement box can exceed the former 4 mm broad margin.
# Expand bone candidate bounds to the full intended step, never narrow.
s=s.replace(".replace('middle-','deltpost-')",".replace('middle-','deltpost-').replace('w0.max(0)+4<low','w0.max(0)+float(os.environ.get(\\'POLAR_BROAD\\',\\'12\\'))<low').replace('w0.min(0)-4>high','w0.min(0)-float(os.environ.get(\\'POLAR_BROAD\\',\\'12\\'))>high')")
exec(compile(s,'polar-guard-prep','exec'))
Y0=Y.copy();N=len(Y0);p=Path(os.environ['POLAR_GUIDE']);zg=np.load(p);assert all(np.array_equal(zg[k],z[k])for k in ['lo','n','step','pinHumerus','referenceRotation']);U=zg['field'].copy();U[fixed]=Y0[fixed];delta=U-Y0;trust=float(np.abs(delta).max())+1e-6;assert float(os.environ.get('POLAR_BROAD','12'))>np.sqrt(3)*trust
active=np.flatnonzero(np.linalg.norm(delta,axis=1)>1e-10);free=active;m.localCols=(active[:,None]*3+np.arange(3)).ravel()
tag=seed+'-polar-rollback2030-'+p.stem.split('-t')[-1]
def nop(*_):pass
rows=denseGuard.setup(Y0,trust,nop);print('polar guide',p.name,'max node step',trust,'active',len(active),'bone guards',[(x['bone'],x['guardPoints'])for x in rows],flush=True)
exec(compile(Path('research/20261231-2000/rollback-proposal2000.py').read_text(),'rollback-proposal','exec'))
initial=metrics(Y0);print('raw ideal-integrated screen/coverage',screen.metric(U)['loss'],coverage.metric(U)['loss'],flush=True)
V,hist=repairProposal(U,limit=int(os.environ.get('POLAR_REPAIR_ITERS','65')))
if V is None:
 print('polar material/depth rollback failed',hist[-5:],flush=True);V=Y0.copy();q=initial
else:
 q=metrics(V);q['denseStep']=denseGuard.check(V)
 if not good(q)or q['denseStep']['bad']or q['denseStep']['unresolved']or q['screen']['loss']>initial['screen']['loss']*1.001 or q['coverage']['loss']>initial['coverage']['loss']*1.002:
  print('polar diagnostic finite check not accepted',q['screen']['loss'],q['coverage']['loss'],q['denseStep']['bad'],flush=True);V=Y0.copy();q=initial
p0=(pos(V)[:nraw]*S).astype('<f4');assert np.array_equal(p0[C],t.target[C]);out=D/(tag+'.npz');np.savez_compressed(out,lo=lo,n=n,step=h,field=V,referenceRotation=T,position=p0,pinHumerus=ownerFixed,pinTrunk=np.empty(0,int));meta=dict(scope=__doc__,seed=seed,guideFile=str(p.name),tag=tag,trustMm=trust,initial=initial,final=q,history=hist,fieldSHA=H(V.tobytes()),positionSHA=H(p0.tobytes()),fileSHA=H(out.read_bytes()),releaseReady=False)
(D/(tag+'.json')).write_text(json.dumps(meta,indent=2));print(tag,'DONE',q['screen']['loss'],q['coverage']['loss'],'same',np.array_equal(V,Y0),flush=True)
denseGuard.close()
for b in B:b.mesh.close()
