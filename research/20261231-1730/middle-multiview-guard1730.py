"""Source-supported multi-view soft fit for 105 middle trapezius.
Use 379 rear/profile actual-pixel witnesses; all outside the verified H2
cube. Exact original owner rows and all patch nodes freeze. Preserve
prior bone samples, additional dense neighborhood samples, contact
proxy, old source-ray objective and original shape bands. Full assembled
exact pair/bone/visual tests remain separate."""
from pathlib import Path
p0=Path('research/20261231-1630/middle-patch-protected-contact1630.py').read_text()
old="exec(compile(p,'middle-patch-protected-contact','exec'))"
exec(compile(p0.rsplit(old,1)[0],'patch-protected-source-prepare','exec'))
patch=r"""
s=s.replace("tag=seed+'-patchguard1630'","tag=seed+'-multiview1730'")
# Dense additional witnesses on the precise local source neighborhood.
s=s.replace("X0=sample(X);old=sample(t.Y);jj,ww=",'''X0=sample(X);old=sample(t.Y)
from scipy.spatial import cKDTree
mvr=json.load(gzip.open('../grid1700/yaws-actual-1700/multiview-ray-targets1730.json.gz'));mvt=[r for r in mvr['rows']if r['muscle']=='v59TrapMiddle'];assert len(mvt)==379
mvX=np.asarray([r['sourceMm']for r in mvt]);mvT=np.asarray([r['targetMm']for r in mvt]);mvYaw=np.array([r['yaw']for r in mvt]);mvJ,mvW=g.weights(mvX,lo,n,h)
assert not np.any(((mvX>=localPatch['lo'])&(mvX<=localPatch['lo']+(localPatch['n']-1)*2)).all(1))
mvWeights=np.array([250./(mvYaw==r).sum()for r in mvYaw])
PP=D/'middle-last-local-h2-1600-combined-adaptive1630-part';xp=np.fromfile(PP/'middle-source-mm.bin','<f8').reshape(-1,3);fp=np.fromfile(PP/'middle-faces.bin','<u4').reshape(-1,3);ep=np.unique(np.sort(fp[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);dense=np.r_[xp,xp[ep].mean(1),xp[fp].mean(1)];near=dense[cKDTree(mvX).query(dense,distance_upper_bound=5.)[0]<5.]
assert not np.any(((near>=localPatch['lo'])&(near<=localPatch['lo']+(localPatch['n']-1)*2)).all(1))
nj,nw=g.weights(near,lo,n,h);old=np.r_[old,np.einsum('ij,ijk->ik',nw,z['field'][nj])];X0=np.r_[X0,near];print('multiview source targets',len(mvt),'extra dense samples',len(near),flush=True);jj,ww=''')
i=s.index('def metrics(Y,grad=False):')
s=s[:i]+'''
def mvMetric(Y,grad=False):
 v=np.einsum('ij,ijk->ik',mvW,Y[mvJ]);d=v-mvT;loss=float(np.sum(mvWeights[:,None]*d*d))
 if grad:return loss,scatter(mvJ,mvW,2*mvWeights[:,None]*d)
 return loss
'''+s[i:]
s=s.replace("+60*contactLoss","+60*contactLoss\n if grad:mvLoss,mvGrad=mvMetric(Y,True);GG+=(8./12)*mvGrad\n else:mvLoss=mvMetric(Y)\n loss+=8*mvLoss")
s=s.replace("'contactProxyLoss':contactLoss,'loss':loss","'contactProxyLoss':contactLoss,'multiviewRMSMm':float(np.sqrt(mvLoss/1000)),'multiviewLoss':mvLoss,'loss':loss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:","and v['contactProxyLoss']<=q['contactProxyLoss']+1e-8 and v['multiviewLoss']<q['multiviewLoss']-1e-8 and v['bad']<=q['bad']:")
# Some seed-only H4 bone reserve exists in frozen H2 cube; no worsening,
# exact assembled surface still requires zero adverse.
s=s.replace("time.time()-ts>360","time.time()-ts>360")
s=s.replace("trust=.1","trust=.10")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(patch)+'\nHOOK=guard+needle')
exec(compile(p,'middle-multiview-guard','exec'))
