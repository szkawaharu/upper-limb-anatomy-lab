"""Reproduce the original exact high-angle chart, using the original checked-in
LP and local-face repair algorithms. Never accept outputs unless historical SHA matches."""
from replay_p90_extension0500 import *
from temporal_shared_field import normalized_volume_gradient
import sys
N=lambda v:np.linalg.norm(v,axis=-1)
O=P('recovery1226-1830/work/next90');O.mkdir(parents=True,exist_ok=True);T=P('recovery1226-1730/work/next80')
class PecChart:
 def __init__(self,p):
  self.path=P(p);v=np.load(p);self.X=v['rest'];self.F=v['sourceFaces'];self.C=v['classes'];self.A=v['anglesDeg'];self.steps=np.rint(self.A*32).astype(int);self.Q=v['nodesWorldFloat32'];self.world_cache={}
 def world(self,st):
  i=np.searchsorted(self.steps,st);assert self.steps[i]==st;q=self.Q[i].astype(float)/s
  b=R[90,st]['clavicle'];q[self.C==1]=self.X[self.C==1];q[self.C==2]=Rotation.from_quat(b['q']).apply(self.X[self.C==2]-np.array(b['rest'])/s)+np.array(b['p'])/s
  return q
p=O/'1830-p90-trap-80-90-initial.npz'
initial(80,90,T/'1730-p90-trap-0-80-final-joined.npz',p,'0485af6b8932f32a293d39180a4b0b28313b8ad297a0ed87b6063692e7471ef7')
v=np.load(p);Q=v['nodesWorldFloat32'];A=v['anglesDeg']
# Original static bad-face/edge identification, exactly as source script.
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);E=E[L>=.5];L=L[L>=.5];A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);q=X[F]-ctr;V0=float(np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6);rows=[]
for k,e in enumerate(A):
 vv=Q[k].astype(float)/s;ar=N(np.cross(vv[F[:,1]]-vv[F[:,0]],vv[F[:,2]]-vv[F[:,0]]))/A0;er=N(vv[E[:,1]]-vv[E[:,0]])/L
 rows.append(dict(elev=float(e),areaBad=np.flatnonzero((ar<.5)|(ar>2)).tolist(),edgeBad=np.flatnonzero((er<.5)|(er>2)).tolist()))
p.with_suffix('.json').write_text(json.dumps({'rows':rows}))
print('static source bad face/edge count',sum(len(x['areaBad'])+len(x['edgeBad'])for x in rows),flush=True)
del Q,v
src=P('../repo/research/20261226-1830')
# Saved original LP source; prerequisites replaced only by minimal equivalent reader.
t=(src/'p90_seed_sequential90.py').read_text().replace('import p90_native_guard90\nfrom pec_chart2030 import *\n','')
exec(compile(t,'exact historic LP source','exec'))
assert H(O/'1830-p90-trap-80-90-sequential.npz')=='0e9e0bfca15c05ac0c08aaad0a8bd9ab3adb24ad81d3d06ef7ce54db0702e162'
t=(src/'p90_90_smallface_repair.py').read_text().replace('import p90_native_guard90\nfrom pec_chart2030 import *\n','')
lo=t.index('proof=J(');hi=t.index('ids=np.unique',lo);t=t[:lo]+t[hi:];t=t.replace("shapeSourceSHA=H(P('recovery0100/work')/(p.stem+'-shape-volume.json')),","")
exec(compile(t,'exact historic local repair','exec'))
final=O/'1830-p90-trap-80-90-smallface.npz';assert H(final)=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
# Original exact final archive SHA is a hard gate.
a=np.load(T/'1730-p90-trap-0-80-final-joined.npz');b=np.load(final);assert all(np.array_equal(a[k],b[k])for k in ['rest','sourceFaces','classes']);assert np.array_equal(a['nodesWorldFloat32'][-1],b['nodesWorldFloat32'][0])
save(O/'1830-p90-trap-0-90-joined.npz',np.r_[a['anglesDeg'],b['anglesDeg'][1:]],np.concatenate([a['nodesWorldFloat32'],b['nodesWorldFloat32'][1:]]),'a3121a4d636e7e1ae2ba484a77064b8ca378c48bde95fa369ad8e22b56fc8f12')
