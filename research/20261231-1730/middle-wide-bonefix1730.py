"""Local bone-first correction of one independently identified adverse
scapula source point in wide multi-view fit. Include adaptive samples
on its original parent and protect dense neighborhood; stricter local
objective only, unchanged 0.1 source-relative full surface gate."""
from pathlib import Path
p0=Path('research/20261231-1630/adaptive-h4-correct1630.py').read_text()
old="exec(compile(p,'adaptive-h4-correct','exec'))";exec(compile(p0.rsplit(old,1)[0],'adaptive-prep','exec'))
extra=r"""
s=s.replace("tag=seed+'-adaptive1630'","tag=seed+'-widebonefix1730'")
s=s.replace("receipt=json.load(open(dr/'adaptive-bone-surface1630.json'));vp=np.unique(np.asarray([x['sourceMm']for rr in receipt['rows']for x in rr['adverseWitnesses']]),axis=0);assert len(vp)==3;","receipt=json.load(open('../grid1730/wide-tight/tight-bone-shoulder-1730.json'));vp=np.unique(np.asarray([x['sourceMm']for rr in receipt['rows']for x in rr['adverseWitnesses']]),axis=0);assert len(vp)==1;")
s=s.replace("near=np.r_[dense[inside],vp];prior=","pa=np.fromfile(PP/'middle-parents.bin','<u4');pid=np.unique([x['originalParent']for rr in receipt['rows']for x in rr['adverseWitnesses']]);BC=np.array([[i,j,16-i-j]for i in range(17)for j in range(17-i)],float)/16;fine=np.einsum('ij,njk->nik',BC,xp[fp[np.isin(pa,pid)]]).reshape(-1,3);near=np.unique(np.r_[dense[inside],vp,fine],axis=0);prior=")
s=s.replace("ex=np.maximum(dep-.1,0)","ex=np.maximum(dep-np.where(self.ids>=len(sample(X)),.0985,.1),0)")
# Target near-surface points with stricter local objective; exact threshold
# and post-gate remain the original 0.1 mm.
s=s.replace("bad=(np.maximum(-d,0)-bone.reserve)>.1;","bad=(np.maximum(-d,0)-bone.reserve)>np.where(bone.ids>=len(sample(X)),.0985,.1);")
s=s.replace("trust=.02","trust=.01").replace("time.time()-ts>360","time.time()-ts>180")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(extra)+'\nHOOK=guard+needle')
exec(compile(p,'middle-wide-bonefix','exec'))
