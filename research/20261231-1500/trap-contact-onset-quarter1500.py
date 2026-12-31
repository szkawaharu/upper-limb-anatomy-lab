"""Research snapshots at actual intervening solver poses. Existing owner
identities and source partition unchanged. Not a release or runtime change."""
from pathlib import Path
import sys
s=Path('research/20261231-1500/trap-owner-continuous1500.py').read_text()
exec(s[:s.index('rows=[];summary=[];worst={}')])
rig=json.load(open(D/'rig-dense-eighth1500.json'));assert len(rig['rows'])==1369
knots=[np.load(P/f'trap-sampled-{a}.npz')for a in angles[:4]]+[prior,prior]
fields=np.array([k['field']for k in knots]);lifts=[lift(poses[a])for a in angles];residual=fields[:,free]-np.array(lifts)[:,free];pc=PchipInterpolator(angles,residual,axis=0);receipt=[]
for a in [124.25,124.5,124.75]:
 b=next(r['bones']for r in rig['rows']if r['angle']==a)
 v=lift(b);v[free]+=pc(a);q,T=quality(v,b);miss,err,sha=exact_owner(v,b);assert miss==0 and q['badTets']==q['monoBad']==0
 f=P/f'trap-intermediate-{a}-1500.npz';np.savez_compressed(f,lo=lo,n=n,step=h,field=v,referenceRotation=T,pinTrunk=pa,pinClavicle=pb)
 receipt.append(dict(angle=a,bones=b,fileSHA=H(f.read_bytes()),ownerSHA=sha,**q))
(D/'trap-contact-onset-quarter1500.json').write_text(json.dumps({'sourceSHA':m['sourceRestSHA'],'rows':receipt,'releaseReady':False},indent=2))
