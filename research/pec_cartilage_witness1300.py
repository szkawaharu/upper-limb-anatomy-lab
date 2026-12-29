"""Same original actual-body pose and bone surfaces; independently compare soft-bone guidance with previous candidate. Prior visual is source baseline only, not a new rendering."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-cartilage-witness1300');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
G=folder('gap1200');A=folder('raw1200');C=folder('three1200');V0=folder('visual1200')
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90')
rr=json.load(open(C/'receipt.json'))['rows'][0];rv=json.load(open(V0/'receipt.json'));assert rv['complete'];assert len(rv['upload'])==12 and all(x['facesExact']and x['pinsExact']for x in rv['upload'])
assert rv['frames'][0]['shots']['normal']['pngSHA']==rv['frames'][-1]['shots']['normal']['pngSHA']
for f in rv['frames']:
 for mode,x in f['shots'].items():assert H((V0/(f['tag']+'-'+mode+'.png')).read_bytes())==x['pngSHA']
names=['v60PecStern','v60PecAbd','v60PecClav'];candidates={}
for z in rr['sets']:
 p=C/z['file'];assert H(p.read_bytes())==z['sha256'];candidates[z['id'],z['raw']]=p
body={}
for m in rv['body']['rows']:
 out={}
 for field in ['positions','rest','faces','weights']:
  q=m[field];p=V0/q['path'];assert H(p.read_bytes())==q['sha'];dt='<u4'if field=='faces'else'<f4';out[field]=np.fromfile(p,dt)
 body[m['id']]={'V':out['rest'].reshape(-1,3).astype(float)/s,'Y':out['positions'].reshape(-1,3).astype(float)/s,'F':out['faces'].reshape(-1,3).astype(int),'pin':(out['weights']==0)|(out['weights']==1)}
assert len(body)==17
for id in names:
 z=body[id];X=np.fromfile(candidates[id,False],'<f4').reshape(-1,3);assert X.shape==z['Y'].shape and np.array_equal(X[z['pin']],(z['Y'][z['pin']]*s).astype('<f4'))
 z['C']=X.astype(float)/s
raw={}
for id in names:
 q=np.load(A/id/'source-raw-and-lift.npz');p=np.load(candidates[id,True]);assert np.array_equal(q['faces'],p['faces'])
 raw[id]={'V':q['positionsMm'],'Y':q['diagnosticLiftMm'],'C':p['positionsMm'],'F':q['faces'].astype(int),'pin':q['rawFixed0']|q['rawFixed1']}
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
def pair(X,z,Y,y,self_=False):
 if not ((X.min(0)<=Y.max(0)+1e-7)&(Y.min(0)<=X.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(X[z['F']],Y[y['F']],z['F']if self_ else None,y['F']if self_ else None,self_)


S=folder('soft1230');N=folder('normal1300')
for D,name in [(S,'soft'),(N,'normal')]:
 rec=json.load(open(D/'receipt.json'))['rows'][0]
 for z in rec['sets']:
  p=D/z['file'];assert H(p.read_bytes())==z['sha256'];id=z['id']
  if z['raw']:
   q=np.load(p);r=raw[id];assert np.array_equal(q['faces'],r['F']);r[name]=q['positionsMm']
  else:r=body[id];r[name]=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s
  assert np.array_equal(r[name][r['pin']],r['C'][r['pin']])
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bone=Bone(next(x['file']for x in manifest if x['id']=='cartR5'),identity)
Pnts=vtk_to_numpy(bone.poly.GetPoints().GetData()).astype(float)
cells=bone.poly.GetPolys();F=vtk_to_numpy(cells.GetConnectivityArray()).reshape(-1,3)
E=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);q,c=np.unique(np.sort(E,axis=1),axis=0,return_counts=True)
rev=(E[:,0]<E[:,1]).astype(int)*2-1;_,inv=np.unique(np.sort(E,axis=1),axis=0,return_inverse=True);ori=np.bincount(inv,weights=rev)
mesh={'vertices':len(Pnts),'triangles':len(F),'boundaryEdges':int((c==1).sum()),'nonmanifoldEdges':int((c>2).sum()),'inconsistentOrientedPairs':int(((c==2)&(ori!=0)).sum())}
def winding(p):
 a,b,c=(Pnts[F]-p).transpose(1,0,2);na=norm(a);nb=norm(b);nc=norm(c);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
out=[]
for tag,B in [('common',body),('raw',raw)]:
 z=B['v60PecStern'];f=z['F'];e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);ids=[(i,)for i in range(len(z['V']))]+list(map(tuple,e))+list(map(tuple,f))
 def sample(X):return np.concatenate([X,X[e].mean(1),X[f].mean(1)])
 xyz={k:sample(z[k])for k in ['V','C','soft','normal']}
 depths={k:np.maximum(-bone.signed(x,False,margin=.5),0)for k,x in xyz.items()}
 added={k:depths[k]-depths['V']for k in ['C','soft','normal']}
 # Every affected sample for any candidate, with deterministic maximum-depth checks.
 idx=np.flatnonzero(np.maximum.reduce(list(added.values()))>.1);records=[]
 for i in idx:
  w={k:winding(xyz[k][i])for k in xyz};signed={k:float(bone.d.EvaluateFunction(xyz[k][i]))for k in xyz}
  # independent closed mesh sign away from boundary, report ambiguous instead of assuming.
  info={k:('ambiguous'if abs(w[k])>1e-3 and abs(abs(w[k])-1)>1e-3 else 'inside'if abs(w[k])>.5 else 'outside')for k in w}
  records.append({'sample':int(i),'vertices':[int(j)for j in ids[i]],'allPinned':bool(z['pin'][list(ids[i])].all()),'winding':w,'signed':signed,'windingClass':info,'added':{k:float(added[k][i])for k in added},'coord':{k:xyz[k][i].tolist()for k in xyz}})
 summary={'type':tag,'samples':len(idx),'sourceSignDisagreement':sum(x['windingClass']['V']!='ambiguous'and (x['signed']['V']<0)!=(x['windingClass']['V']=='inside') and abs(x['signed']['V'])>1e-7 for x in records),'normalSignDisagreement':sum(x['windingClass']['normal']!='ambiguous'and (x['signed']['normal']<0)!=(x['windingClass']['normal']=='inside') and abs(x['signed']['normal'])>1e-7 for x in records),'normalAmbiguous':sum(x['windingClass']['normal']=='ambiguous'for x in records),'normalMax':max(records,key=lambda x:x['added']['normal']),'normalWorst5':sorted(records,key=lambda x:x['added']['normal'],reverse=True)[:5]}
 out.append({'summary':summary,'records':records});print('CARTILAGE_WITNESS',json.dumps({'mesh':mesh,**summary},default=lambda x:x.item()),flush=True)
(O/'receipt.json').write_text(json.dumps({'mesh':mesh,'diagnostics':out,'releaseReady':False},indent=2,default=lambda x:x.item()))
