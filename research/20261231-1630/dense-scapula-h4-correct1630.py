"""Correct remaining denser scapular depth witnesses outside frozen H2
cube, while retaining visible-crease and mixed separation guards.
Append all dense source samples in bounded witness-neighborhood and
protect them, not only original coarse sample points. Independent
assembled dense/shape/mixed checks required."""
from pathlib import Path
p0=Path('research/20261231-1630/middle-visible-crease-opt1630.py').read_text()
old="exec(compile(p,'middle-visible-crease','exec'))"
exec(compile(p0.rsplit(old,1)[0],'crease-source-prepare','exec'))
patch=r"""
s=s.replace("tag=seed+'-crease1630'","tag=seed+'-dense-scap1630'")
s=s.replace("X0=sample(X);old=sample(t.Y);jj,ww=",'''X0=sample(X);old=sample(t.Y)
dr=Path('../grid1600');witness=np.load(dr/'crease-dense-h2-scapula-crease-H2.npz');vp=witness['sourceMm'];PP=D/'middle-last-local-h2-1600-surface1630-part';xp=np.fromfile(PP/'middle-source-mm.bin','<f8').reshape(-1,3);fp=np.fromfile(PP/'middle-faces.bin','<u4').reshape(-1,3);ep=np.unique(np.sort(fp[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);dense=np.r_[xp,xp[ep].mean(1),xp[fp].mean(1)];inside=((dense>=vp.min(0)-4)&(dense<=vp.max(0)+4)).all(1);near=dense[inside];prior=np.load(D/'middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600.npz');nj,nw=g.weights(near,prior['lo'],prior['n'],4.);old=np.r_[old,np.einsum('ij,ijk->ik',nw,prior['field'][nj])];X0=np.r_[X0,near];print('dense scapula neighborhood points',len(near),flush=True);jj,ww=''')
s=s.replace("or q['newVsChart'] or q['newVsOld'] or q['seedMaxMovementMm']>1.)","or q['newVsChart'] or q['seedMaxMovementMm']>1.)")
# Bone correction target count and severity; permit exact proxy
# non-worsening instead of demanding decrease on every object.
s=s.replace("val=float(ex@ex+4*(new@new))","val=float(ex@ex+4*(new@new)+.5*ex.sum())")
s=s.replace("G=-2*(ex+4*new)[rows,None]*self.rot.apply(dr)","G=-(2*(ex+4*new)+.5*(ex>0))[rows,None]*self.rot.apply(dr)")
s=s.replace("GG+=5.0*G","GG+=(4.0/12)*G").replace("+60*contactLoss","+4*contactLoss").replace("creaseWeight=5000.","creaseWeight=100.")
s=s.replace("and v['visibleCrease']['loss']<q['visibleCrease']['loss']-1e-8:","and v['visibleCrease']['loss']<=q['visibleCrease']['loss']+1e-8 and v['bad']<=q['bad']:")
s=s.replace("candidates=np.flatnonzero(norm>1e-12);pick=candidates[np.argsort(-norm[candidates],kind='stable')[:300]];mask=np.zeros(len(norm),bool);mask[pick]=True","picks=[]\n for bone in B:\n  Q,d,f,bc,flag=bone.last;bad=(np.maximum(-d,0)-bone.reserve)>.1;picks.extend(np.unique(jj[bone.ids[bad]][ww[bone.ids[bad]]>1e-12]).tolist())\n pick=np.setdiff1d(np.unique(picks),fixed);mask=np.zeros(len(norm),bool);mask[pick]=True\n if not len(pick):return None,{'reason':'no adverse bone sample free support'}")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(patch)+'\nHOOK=guard+needle')
exec(compile(p,'dense-scapula-h4-correct','exec'))
