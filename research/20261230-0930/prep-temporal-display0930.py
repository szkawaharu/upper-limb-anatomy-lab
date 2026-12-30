"""Reconstruct three exact selected native lat/serratus source poses,
temporal free-node repair and independently archived corrected upper
trapezius together. No product change, static/return actual diagnostic."""
from pathlib import Path
import json,hashlib,zlib,base64,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.transform import Rotation
R=Path('research');D=Path('/tmp/native-lat-field0200');O=Path('/tmp/baseline0700');out=Path('/tmp/temporal-display0930');out.mkdir(exist_ok=True)
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(D/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(D/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
Lf=rd('faces').astype('<u4');L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
q=np.load(O/'serratus-native-repaired-870700.npz');G=q['faces'].astype('<u4');SX=q['restF32'].astype(float)/S;C=q['classes'];B=q['positionsF32'];n=len(L);orig=np.r_[L,B]
baseP=R/'20261230-0800/localarap-risk-revert-40800.npz';guardP=R/'20261230-0900/material-pixel-guard-7-4-0900.npz'
assert H(baseP.read_bytes())=='e11253d16540794582ad4796a6ebcdc70c24bae61c07a7890eca9ff2f2c774f7'and H(guardP.read_bytes())=='0e18cfeef7cff2f91ca9eec65c9201f2c69ba983b712ba88f5e92c258d6735ba'
def expand(p):
 a=np.load(p);z=orig.copy();z[a['index']]=a['position'];return z
base,guard=expand(baseP),expand(guardP)
cP=R/'20261230-0930/guard-temporal-area-coeff0930.npz';co=np.load(cP);ids=co['index'];coef=co['coeff'];manifest=json.load(open(R/'20261230-0930/guard-temporal-area-full0930.json'));assert H(cP.read_bytes())==manifest['coeffSHA']
p=R/'20261230-0200/proof0200.json';j=json.load(open(p));x=next(x for x in j['files']if x['name']=='p85-90-native0200.json');b=zlib.decompress(base64.b64decode(x['data']));assert H(b)==x['sha'];rigs={r['elev']:r['bones']for r in json.loads(b)['rows']}
r=rigs[87]['scapula'];T0=Rotation.from_quat(r['q']);P0=np.array(r['p'])/S
E=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(SX[E[:,1]]-SX[E[:,0]]);a,b=E.T;graph=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(SX),len(SX))).tocsr();d0=dijkstra(graph,indices=np.flatnonzero(C==1),directed=False,min_only=True);d1=dijkstra(graph,indices=np.flatnonzero(C==2),directed=False,min_only=True);w=np.divide(d0,d0+d1,out=np.zeros(len(SX)),where=np.isfinite(d0+d1));w[np.isinf(d0)&np.isfinite(d1)]=1;w[C==1]=0;w[C==2]=1;w=w*w*(3-2*w)
def transport(v,Ln,ang):
 lat=(Ln.astype(float)+v[:n].astype(float)-L.astype(float)).astype('<f4')
 r=rigs[ang]['scapula'];t=Rotation.from_quat(r['q']);p=np.array(r['p'])/S;V=v[n:].astype(float)/S;out=V+w[:,None]*(t.apply(T0.inv().apply(V-P0))+p-V);out[C==1]=SX[C==1];out[C==2]=t.apply(SX[C==2]-np.asarray(r['rest'])/S)+p;out=(out*S).astype('<f4')
 if ang==87:
  assert np.max(N(out.astype(float)-v[n:].astype(float)))/S<.0001;out=v[n:].copy()
 return np.r_[lat,out]
# Exact archived lower trapezius 85–87 source plus XOR recovery; no
# extrapolation, the same corrected upper trapezius as actual 87.
tr=np.load('/tmp/native85-87-0630.npz');TB=tr['nodesWorldFloat32'];delta=np.load(R/'20261230-0630/lower-opt-delta0630.npz');assert str(delta['candidateSHA'])=='b8de2c44ad8c0093d676f69e1de60cef1dee1b6b808993cec551270362be3ead'
v=TB[:,delta['baseIndices']].copy();v.view('<u4')[:,np.searchsorted(delta['baseIndices'],delta['index'])]^=delta['xor'];assert [H(q.tobytes())for q in v]==list(delta['frameSHA']);trp=TB.copy();trp[:,delta['baseIndices']]=v;assert np.array_equal(trp[:,tr['classes']!=0],TB[:,tr['classes']!=0]);assert H(trp[-1].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
Tf=tr['sourceFaces'].astype('<u4')
rows=[];poses={};rig=json.load(open(R/'20261230-0630/rig-native85-87.json'))
for ang in [86,86.5,87]:
 source=np.fromfile(f'/tmp/native-lat-lower0630/{ang:g}.f32','<f4').reshape(-1,3);exp=next(r for r in manifest['rows']if r['angle']==ang);assert H(source.tobytes())==exp['sourceLatSHA']
 a=transport(base,source,ang);b0=transport(guard,source,ang);v=b0.astype(float)/S;t=87-ang;v[ids]+=t*coef[0]+t*t*coef[1];b=(v*S).astype('<f4');assert H(a.tobytes())==exp['baseSHA'] and H(b.tobytes())==exp['candidateSHA'],(ang,H(a.tobytes()),H(b.tobytes()),exp)
 ii=np.flatnonzero(tr['anglesDeg']==ang);assert len(ii)==1;trap=trp[ii[0]]
 poses[f'{ang:g}']={'angle':ang,'bones':rig[f'{ang:g}'],'baseSHA':exp['baseSHA'],'candidateSHA':exp['candidateSHA'],'trapSHA':H(trap.tobytes())}
 for mode,V in [('base',a),('candidate',b)]:
  for kind,v0,f0 in [('lat',V[:n],Lf),('serr',V[n:],G),('trap',trap,Tf)]:
   name=f'{ang:g}-{mode}-{kind}.f32';fn=kind+'.u32';vb=v0.astype('<f4').tobytes();fb=f0.astype('<u4').tobytes();(out/name).write_bytes(vb);(out/fn).write_bytes(fb);rows.append({'angle':ang,'mode':mode,'kind':kind,'v':name,'f':fn,'vSHA':H(vb),'fSHA':H(fb),'vertices':len(v0),'faces':len(f0)})
res={'scope':__doc__,'poses':poses,'rows':rows,'coeffSHA':manifest['coeffSHA'],'releaseReady':False};(out/'manifest.json').write_text(json.dumps(res,indent=2));print('verified',len(rows),'exact native payloads',flush=True)
