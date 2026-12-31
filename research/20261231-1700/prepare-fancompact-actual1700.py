"""Matched full/compact actual 105 comparison. Optional preserved
retained-vertex normals computed independently using the same original
triangle-order JS arithmetic; no production path change."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess
D=Path('../grid1400');G=Path('../grid1500');P=D/'actual-fancompact-105-1700';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
full='middle-last-local-h2-1600-combined-adaptive1630';fan='middle-adaptive-fancompact-1700'
for mode,k,t,stem in [('upperfit','v59TrapUpper','trap-intermediate-105-1500-rayfit1530','trap'),('full','v59TrapMiddle',full,'middle'),('fan','v59TrapMiddle',fan,'middle')]:
 p=D/(t+'-part');q=json.load(open(p/'receipt.json'));assert q['ownerFloat32Exact']and q['edgeViolations']==q['areaViolations']==0
 hi=np.fromfile(p/(stem+'-hi.bin'),'<f4');lo=np.fromfile(p/(stem+'-lo.bin'),'<f4');F=np.fromfile(p/(stem+'-faces.bin'),'<u4');dec=hi.astype(float)+lo.astype(float);assert np.array_equal(dec-hi.astype(float),lo.astype(float));r={'mode':mode,'angle':105,'validAngles':[105],'kind':k,'vertices':len(hi)//3,'faces':len(F)//3,'decodedSHA':H(dec.tobytes())}
 for a,b,ext,key in [('hi',hi,'bin','highSHA'),('lo',lo,'bin','lowSHA'),('f',F,'u32','facesSHA')]:
  file=f'{mode}-{k}-{a}.{ext}';(P/file).write_bytes(b.tobytes());r[a]=file;r[key]=H(b.tobytes());assert r[key]==q[key]
 assert r['decodedSHA']==q['decodedSHA'];rows.append(r)
keep=np.load('../grid1700/fan-remap1700.npz')['keptOriginalVertexIds'];keep.astype('<u4').tofile(P/'fan-kept-original.u32')
subprocess.run(['node','research/20261231-1700/prepare-preserved-normal1700.mjs',str(P)],check=True)
rr=dict(rows[-1]);rr['mode']='preserved';rr['normal']='preserved-normal.f32';rr['normalSHA']=H((P/rr['normal']).read_bytes());rows.append(rr)
r=json.load(open(G/'trap-intermediate1500.json'));rig=next(x['bones']for x in r['rows']if x['angle']==105)
(P/'manifest.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'rig':{'105':rig},'releaseReady':False},indent=2));print([(x['mode'],x['kind'],x['faces'])for x in rows],flush=True)
