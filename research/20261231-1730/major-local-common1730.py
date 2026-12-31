"""Local shared-displacement guide at actual major/middle contact witnesses.
This does not merge charts or change source weights. Soft guide limited to
original material points close to the frozen middle and witnessed patch.
Existing contact, material, source/bone and near-separation gates unchanged."""
from pathlib import Path
p=Path('research/20261231-1700/major-rigid-contactguard1700.py').read_text()
needle="exec(compile(s,'major-rigid-contactguard','exec'))"
patch=r'''
s=s.replace("tag=seed+'-contactguard1700'","tag=seed+'-localcommon1730'")
i=s.index('def metrics(Y,grad=False):')
s=s[:i]+"""
from scipy.spatial import cKDTree
MP=D/'middle-last-local-h2-1600-combined-adaptive1630-part'
mr=json.load(open(MP/'receipt.json'));MA=np.fromfile(MP/'middle-source-mm.bin','<f8').reshape(-1,3);MB=np.fromfile(MP/'middle-decoded.bin','<f8').reshape(-1,3)/S
assert H(MA.tobytes())==mr['sourceMmSHA'] and H((MP/'middle-decoded.bin').read_bytes())==mr['decodedSHA']
wr=json.load(gzip.open(D/(seed+'-parts')/'v58RhomboidMajor--v59TrapMiddle-ledger.json.gz'))
wids=np.unique(F[np.unique([a['parentA'] for a in wr['witnesses']])]);near_w,_=cKDTree(X[wids]).query(X);near_mid,_=cKDTree(MA).query(X)
oldtag='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630'
oldz=np.load(D/(oldtag+'.npz'));lc=np.load('../grid1500/middle-last-local-h2-1600.npz')
in_box=lambda v,z,h:((v>=z['lo'])&(v<=z['lo']+(z['n']-1)*h)).all(1)
cwgt=mass*np.square(np.maximum(1-near_w/8,0))*np.square(np.maximum(1-near_mid/12,0))
cwgt[~in_box(X,oldz,4)]=0
ids=np.flatnonzero(cwgt>0);assert len(ids)>0
tgtj,tgtw=g.weights(X[ids],oldz['lo'],oldz['n'],4)
localTarget=np.einsum('ij,ijk->ik',tgtw,oldz['field'][tgtj])
lj=np.flatnonzero(in_box(X[ids],lc,2))
if len(lj):
 qj,qw=g.weights(X[ids[lj]],lc['lo'],lc['n'],2)
 localTarget[lj]=np.einsum('ij,ijk->ik',qw,lc['field'][qj])
weights0=cwgt[ids];weights0*=1000/weights0.sum()
print('local common source region',len(wids),len(ids),'fine',len(lj),'dist',float(near_mid[ids].max()),flush=True)
def localCommon(P,grad=False):
 diff=P[ids]-localTarget
 loss=float(np.sum(weights0[:,None]*diff*diff))
 if grad:return loss,scatter(jraw[ids],wraw[ids],2*weights0[:,None]*diff)
 return loss
"""+s[i:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.15*fl+30*contactLoss","loss=12*sum(x['loss']for x in rows)+.15*fl+30*contactLoss\n if grad:lcLoss,lcG=localCommon(P,True);GG+=(.35/12)*lcG\n else:lcLoss=localCommon(P)\n loss+=.35*lcLoss")
s=s.replace("'contactProxyLoss':contactLoss,'loss':loss","'contactProxyLoss':contactLoss,'localCommonRMSMm':float(np.sqrt(lcLoss/1000)),'localCommonPoints':len(ids),'loss':loss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:","and v['contactProxyLoss']<q['contactProxyLoss']-1e-8 and v['localCommonRMSMm']<=q['localCommonRMSMm']+1e-9:")
s=s.replace("time.time()-ts>330","time.time()-ts>420")
'''
p=p.replace(needle,patch+'\n'+needle)
exec(compile(p,'major-local-common1730','exec'))
