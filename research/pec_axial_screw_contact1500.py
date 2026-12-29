"""Research-only actual source-labelled union surface checks. Compare each
candidate to its own unchanged raw union rest, not face counts from a different
mesh. Retain and test every original minor component separately."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=P('research');O=P('test-results/v077-axial-screw-contact1500');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
U=folder('screw1500');rawRoot=folder('raw1430');G=folder('gap1430');g=json.load(open(G/'receipt.json'));fr=next(x for x in g['frames']if x['pose']['tag']=='plane90')
B=folder('visual1430');br=json.load(open(B/'receipt.json'));assert br['complete'];body={}
for m in br['body']['rows']:
 o={}
 for k in ['positions','rest','faces','weights']:
  p=B/m[k]['path'];assert H(p.read_bytes())==m[k]['sha'];o[k]=np.fromfile(p,'<u4'if k=='faces'else'<f4')
 body[m['id']]={'V':o['rest'].reshape(-1,3).astype(float)/s,'Y':o['positions'].reshape(-1,3).astype(float)/s,'F':o['faces'].reshape(-1,3).astype(int)}
assert len(body)==17
names=['v60PecStern','v60PecAbd','v60PecClav'];minor={};raw={}
Q=folder('rawunion1430')/'raw-principal-union.npz';assert H(Q.read_bytes())=='632c07d01df32c4ffc6da19b40ba6d94194d1ee7b06ef6f8508eec0abb6a35a0';q=np.load(Q);V,vm=np.unique(q['positionsMm'],axis=0,return_inverse=True);F=vm[q['faces']];reg=q['region'];par=q['originalFace'];rawUnion={'V':V,'F':F}
for i,k in enumerate(names):
 d=np.load(rawRoot/k/'source-raw-and-lift.npz');X=d['positionsMm'];G0=d['faces'];raw[k]={'V':X,'F':G0}
 if i==1:major=np.arange(len(X))
 else:major=np.load(next(P('/tmp/'+('stern'if i==0 else'clav')).rglob('quality-exact-tets.npz')))['rawMajorIndices']
 mask=np.ones(len(X),bool);mask[major]=False;mids=np.flatnonzero(mask);mf=G0[mask[G0].all(1)];rem=np.full(len(X),-1,int);rem[mids]=np.arange(len(mids))
 minor[k]={'ids':mids,'V':X[mids],'F':rem[mf],'fixed':(d['rawFixed0']|d['rawFixed1'])[mids]}
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
def pair(a,b,X,Y,SELF=False):
 if len(a['F'])==0 or len(b['F'])==0:return set(),set(),0
 if not ((X.min(0)<=Y.max(0)+1e-7)&(Y.min(0)<=X.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(X[a['F']],Y[b['F']],a['F']if SELF else None,b['F']if SELF else None,SELF)
def result(base,new):
 return {'rest':len(base[0]),'candidate':len(new[0]),'new':len(new[0]-base[0]),'removed':len(base[0]-new[0]),'newUnresolved':len(new[1]-base[1])}
# Source geometry's own intersections: not assumed zero simply because manifold.
baseSelf=pair(rawUnion,rawUnion,V,V,True)
others={k:z for k,z in body.items()if k not in names}
basePairs={k:pair(rawUnion,z,V,z['V'])for k,z in others.items()};baseMinor={k:pair(rawUnion,m,V,m['V'])for k,m in minor.items()if len(m['F'])}
minorSelf={k:pair(m,m,m['V'],m['V'],True)for k,m in minor.items()if len(m['F'])}
minorBody={(k,j):pair(m,z,m['V'],z['V'])for k,m in minor.items()if len(m['F'])for j,z in others.items()}
# Actual bone atlas already SHA-pinned by the ordinary viewer.
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bs=[(k,fn,fr['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
for e in manifest:
 if e['id'] in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):bs.append((e['id'],e['file'],identity))
bones=[(k,Bone(fn,rig)) for k,fn,rig in bs];assert len(bones)==18
def sample(X,F):
 e=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 return np.concatenate([X,X[e].mean(1),X[F].mean(1)])
def shape(X,Y,F):
 a=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1);b=np.linalg.norm(np.cross(Y[F[:,1]]-Y[F[:,0]],Y[F[:,2]]-Y[F[:,0]]),axis=1)
 er=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);s0=np.linalg.norm(X[er[:,1]]-X[er[:,0]],axis=1);s1=np.linalg.norm(Y[er[:,1]]-Y[er[:,0]],axis=1)
 return {'areaZeroRest':int((a==0).sum()),'areaBandOut':int(((b[a>0]/a[a>0]<.5)|(b[a>0]/a[a>0]>2)).sum()),'edgeBandOut':int(((s1[s0>0]/s0[s0>0]<.5)|(s1[s0>0]/s0[s0>0]>2)).sum())}
Q0=sample(V,F);bone0={k:np.maximum(-b.signed(Q0,False,margin=.5),0)for k,b in bones}
rows=[]
receipt=json.load(open(U/'receipt.json'));globalFile=next(x for x in receipt['files'] if x['name']=='screw-union-global.npz')
for row in [{'variant':'screw','globalSha':globalFile['sha256'],'files':receipt['files']}]:
 k=row['variant'];p=U/(k+'-union-global.npz');assert H(p.read_bytes())==row['globalSha'];q=np.load(p);assert np.array_equal(q['sourceMm'],V)and np.array_equal(q['faces'],F)and np.array_equal(q['region'],reg)and np.array_equal(q['originalFace'],par)
 # Renderer Float32 world-roundtrip; original source positions remain exact in rest tests.
 X=(q['positionsMm']*s).astype('<f4').astype(float)/s
 out={'variant':k,'principalShape':shape(V,X,F),'principalSelf':result(baseSelf,pair(rawUnion,rawUnion,X,X,True)),'bodyPairs':[],'minor':[]}
 for name,z in others.items():
  out['bodyPairs'].append({'muscle':name,**result(basePairs[name],pair(rawUnion,z,X,z['Y']))})
 M=[]
 for name,m in minor.items():
  if not len(m['F']):continue
  rec=next(x for x in row['files']if x.get('variant')==k+'Raw'and x['id']==name);f=U/rec['name'];assert H(f.read_bytes())==rec['sha256'];r=np.load(f);assert np.array_equal(r['faces'],raw[name]['F']);Y=(r['positionsMm'][m['ids']]*s).astype('<f4').astype(float)/s
  M.append({'name':name,'principal':result(baseMinor[name],pair(rawUnion,m,X,Y)),'self':result(minorSelf[name],pair(m,m,Y,Y,True)),'bodyPairs':[{'name':j,**result(minorBody[name,j],pair(m,z,Y,z['Y']))}for j,z in others.items()]})
 out['minor']=M
 Q1=sample(X,F);bonesRows=[]
 for name,b in bones:
  p=np.maximum(-b.signed(Q1,True,margin=.5),0);d=p-bone0[name];bonesRows.append({'bone':name,'over.1':int((d>.1).sum()),'maxAdditionalMm':float(max(d.max(),0))})
 out['principalBone']=bonesRows;rows.append(out)
 print('UNION_CONTACT_SUMMARY',json.dumps({'variant':k,'principalShape':out['principalShape'],'principalSelf':out['principalSelf'],'bodyNew':sum(x['new']for x in out['bodyPairs']),'bodyUnresolved':sum(x['newUnresolved']for x in out['bodyPairs']),'principalBoneNew':sum(x['over.1']for x in bonesRows),'principalBoneMaxMm':max(x['maxAdditionalMm']for x in bonesRows),'bodyPairs':out['bodyPairs'],'minor':M}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
