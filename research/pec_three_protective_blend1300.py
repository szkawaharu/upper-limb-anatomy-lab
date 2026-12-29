"""Same original actual-body pose and bone surfaces; independently compare soft-bone guidance with previous candidate. Prior visual is source baseline only, not a new rendering."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-three-protective-blend1300');O.mkdir(parents=True,exist_ok=True)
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


N=folder('normal1300');nr=json.load(open(N/'receipt.json'))['rows'][0];assert nr['name']=='threeSurfaceBoneNormal'
for z in nr['sets']:
 id=z['id'];p=N/z['file'];assert H(p.read_bytes())==z['sha256']
 if z['raw']:
  q=np.load(p);r=raw[id];assert np.array_equal(q['faces'],r['F']);r['N']=q['positionsMm']
 else:r=body[id];r['N']=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s
 assert np.array_equal(r['N'][r['pin']],r['C'][r['pin']])
# Source-space gate shared by all three muscles, based on independently
# identified harmful *actual* cartilage samples (not new anatomical pins).
from scipy.spatial import cKDTree
W=folder('witness1300');wr=json.load(open(W/'receipt.json'));bad=np.array([r['coord']['V']for z in wr['diagnostics']for r in z['records']if r['added']['normal']-r['added']['C']>.1]);assert len(bad)>0
bad=np.unique(bad,axis=0);tree=cKDTree(bad)
def smooth(a):
 a=np.clip(a,0,1);return a*a*(3-2*a)
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bs=[(k,fn,fr['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
for e in manifest:
 if e['id'] in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):bs.append((e['id'],e['file'],identity))
bones=[(k,Bone(fn,rig))for k,fn,rig in bs];assert len(bones)==18
out=[]
for rad in [-.25,2.,5.,10.]:
 rows=[];shapes={}
 for typ,B in [('common',body),('raw',raw)]:
  shapes[typ]={}
  for id in names:
   z=B[id];F=z['F'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
   w=np.full(len(z['V']),-rad)if rad<0 else smooth(tree.query(z['V'])[0]/rad)
   X=z['C']+(z['N']-z['C'])*w[:,None];assert np.array_equal(X[z['pin']],z['C'][z['pin']]);shapes[typ][id]=X
   def sample(V):return np.concatenate([V,V[E].mean(1),V[F].mean(1)])
   Q0=sample(z['V']);Q1=sample(z['C']);Q2=sample(X);fix=np.r_[z['pin'],z['pin'][E].all(1),z['pin'][F].all(1)];stats=[]
   for bone,b in bones:
    p0=np.maximum(-b.signed(Q0,False,margin=.5),0);pc=np.maximum(-b.signed(Q1,True,margin=.5),0);p=np.maximum(-b.signed(Q2,True,margin=.5),0);d=pc-p0;f=p-p0
    stats.append({'bone':bone,'baselineOver.1':int((d>.1).sum()),'newOver.1':int((f>.1).sum()),'baselineMax':float(max(d.max(),0)),'newMax':float(max(f.max(),0)),'fixedOver.1':int(((f>.1)&fix).sum()),'additionalWorseningOver.1':int(((p-pc)>.1).sum())})
   # Same anatomical surface indices and full relative band counts.
   def surf(V):
    area=norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]));edge=norm(V[E[:,1]]-V[E[:,0]]);return area,edge
   ar,er=surf(z['V']);ap,ep=surf(X);ab,eb=surf(z['C'])
   row={'id':id,'type':typ,'radiusMm':rad,'actualSourceGateMaxMoveMm':float(norm(X-z['C']).max()),'areaOut':int(((ap/ar<.5)|(ap/ar>2)).sum()),'edgeOut':int(((ep/er<.5)|(ep/er>2)).sum()),'baselineAreaOut':int(((ab/ar<.5)|(ab/ar>2)).sum()),'baselineEdgeOut':int(((eb/er<.5)|(eb/er>2)).sum()),'bone':stats};rows.append(row)
   print('PROTECT_BLEND',json.dumps({'id':id,'type':typ,'radiusMm':rad,'old':sum(x['baselineOver.1']for x in stats),'new':sum(x['newOver.1']for x in stats),'oldMax':max(x['baselineMax']for x in stats),'max':max(x['newMax']for x in stats),'fixed':sum(x['fixedOver.1']for x in stats),'worse':sum(x['additionalWorseningOver.1']for x in stats),'areaOut':row['areaOut'],'edgeOut':row['edgeOut']}),flush=True)
 # Only spend full actual pair checks on shape whose bone max and count do not worsen.
 promising=all(sum(x['newOver.1']for x in r['bone'])<=sum(x['baselineOver.1']for x in r['bone'])and max(x['newMax']for x in r['bone'])<=max(x['baselineMax']for x in r['bone'])+1e-7 for r in rows)
 rec={'radiusMm':rad,'rows':rows,'promisingBoneDiagnostic':bool(promising),'releaseReady':False}
 if promising:
  for typ,B in [('common',body),('raw',raw)]:
   for i,k in enumerate(names):
    X=shapes[typ][k]
    for l in names[i:]:
     Y=shapes[typ][l];b0,u0,_=pair(B[k]['C'],B[k],B[l]['C'],B[l],k==l);h,u,_=pair(X,B[k],Y,B[l],k==l)
     rec.setdefault('pairRegression',[]).append({'type':typ,'pair':[k,l],'newRelativeToBaseline':len(h-b0),'newUnresolved':len(u-u0),'baselineCount':len(b0),'count':len(h)})
  print('PROTECT_PAIR',json.dumps({'radiusMm':rad,'pairs':rec.get('pairRegression',[])}),flush=True)
  # Preserve exact candidate diagnostic arrays only; no material volume or physical acceptance.
  for typ,B in [('common',body),('raw',raw)]:
   for id in names:
    z=shapes[typ][id];f=O/f'blend{rad:g}-{typ}-{id}.npz';np.savez_compressed(f,positionsMm=z,faces=B[id]['F']);rec.setdefault('files',[]).append({'name':f.name,'sha256':H(f.read_bytes())})
 out.append(rec);(O/'receipt.json').write_text(json.dumps({'scope':'Actual endpoint common spatial source weight diagnostic, original pins exact. No local tetra volume or release qualification.', 'harmfulSourceSamples':len(bad),'rows':out,'releaseReady':False},indent=2))
