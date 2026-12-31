"""Independent whole 82 source point sample audit of local H2 patch
combined with unchanged audited global H4. Also verify all original raw
and virtual owner high bytes. Not full source triangle/contact proof."""
from pathlib import Path
p=Path('research/20261231-1530/middle-bone105-1530.py').read_text().replace("middle-bone105-1530.json","local-h2-bone1600.json")
needle="exec(compile(s,'middle-bone-depth','exec'))"
extra=r'''
i=s.index("atlas=json.load(")
x="""
G=Path('../grid1500');local=np.load(G/'middle-last-local-h2-1600.npz');zz=np.load(D/'middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600.npz');inside=lambda p:np.all((p>=local['lo'])&(p<=local['lo']+(local['n']-1)*2),axis=1)
def evaluate(p):
 j,v=g.weights(p,zz['lo'],zz['n'],4.);y=np.einsum('ij,ijk->ik',v,zz['field'][j]);s=inside(p);j,v=g.weights(p[s],local['lo'],local['n'],2.);y[s]=np.einsum('ij,ijk->ik',v,local['field'][j]);return y
Y['local-H2']=evaluate(X0)
ownerPts=np.r_[raw[w[par]==1],c[w==1]];b=rig['scapula'];ownerTarget=(Rotation.from_quat(b['q']).apply(ownerPts-np.array(b['rest'])/S)+np.array(b['p'])/S)*S
assert np.array_equal((evaluate(ownerPts)*S).astype('<f4'),ownerTarget.astype('<f4'))
"""
s=s[:i]+x+s[i:]
'''
exec(compile(p.rsplit("exec(compile(p.replace(needle,prefix+needle),'middle-bone105-wrapper','exec'))",1)[0],'middle-bone-prep','exec'))
p=p.replace('middle-bone105-1530.json','local-h2-bone1600.json')
exec(compile(p.replace(needle,prefix+extra+needle),'local-h2-bone-wrapper','exec'))
