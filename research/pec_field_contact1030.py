"""Independent static relative contact diagnostics of research-only alternate pectoralis fields.
Retain exact stock faces and pins; candidate rejection if new source-relative or stock-relative contact.
Dense vertex/midpoint/centroid samples and non-adjacent triangle contacts; not a release certificate."""
from pathlib import Path as P
import numpy as np,json,hashlib,re,collections,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
R=P('research');D=P('/tmp/gap1030');D=next(f.parent for f in D.rglob('receipt.json'));G=P('/tmp/field1030');G=next(f.parent for f in G.rglob('receipt.json'));O=P('test-results/v077-pec-field-contact-1030');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');ref=json.load(open(G/'receipt.json'));s=.00555
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
def load(desc,dt='<f4'):
 b=(D/desc['path']).read_bytes();assert H(b)==desc['sha'];return np.frombuffer(b,dt).copy()
body={}
for row in fr['pose']['targetRows']:
 id=row['id'];V=load(row['rest']).reshape(-1,3).astype(float)/s;Y=load(row['positions']).reshape(-1,3).astype(float)/s;F=load(row['faces'],'<u4').reshape(-1,3).astype(int);w=load(row['weights']);pin=(w==0)|(w==1)
 body[id]={'rest':V,'stock':Y,'F':F,'pin':pin}
 if id=='v59Lat':continue
 rr=next(x for x in ref['rows']if x['muscle']==id)
 for name in ['dqs','dqs-soft-origin2','dqs-soft-origin3']:
  c=rr['surface'][name];b=(G/c['file']).read_bytes();assert H(b)==c['sha256'];X=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(X[pin],Y[pin]);body[id][name]=X
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};bones={}
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:bones[k]=Bone(fn,fr['prep']['bones'][k])
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
for e in manifest:
 if e['group'] not in ('ribs','sternum','cartilage','spine','discs')or re.match(r'^C[1-7]$|^discC',e['id'])or e['id'] in ('cartilageR','cartilageL'):continue
 bones[e['id']]=Bone(e['file'],identity)
variants=['dqs','dqs-soft-origin2','dqs-soft-origin3'];boneRows=[];pairRows=[]
def samples(V,F,E):return np.concatenate([V,V[E].mean(1),V[F].mean(1)])
for id,x in body.items():
 if id=='v59Lat':continue
 V,Y,F,p=x['rest'],x['stock'],x['F'],x['pin'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);rest=samples(V,F,E);stock=samples(Y,F,E);fixed=np.r_[p,p[E].all(1),p[F].all(1)]
 vals={k:samples(x[k],F,E)for k in variants}
 for bone,b in bones.items():
  # Bone helper evaluates exact signed distance only inside source AABB; additional depth diagnostics.
  r0=np.maximum(-b.signed(rest,False,margin=.1),0);r1=np.maximum(-b.signed(stock,True,margin=.1),0)
  for k,C in vals.items():
   d=np.maximum(-b.signed(C,True,margin=.1),0);add=d-r0;old=d-r1
   row={'muscle':id,'bone':bone,'variant':k,'samples':len(d),'sourceRelativeOverPoint1':int((add>.1).sum()),'stockRelativeOverPoint1':int((old>.1).sum()),'maxSourceAdditionalMm':float(max(0,add.max())),'maxStockAdditionalMm':float(max(0,old.max())),'fixedAdditionalOverPoint1':int(((old>.1)&fixed).sum())}
   if row['sourceRelativeOverPoint1']or row['stockRelativeOverPoint1']:boneRows.append(row)
 for k in variants:
  z=[q for q in boneRows if q['muscle']==id and q['variant']==k];print('FIELD_BONE',json.dumps({'muscle':id,'variant':k,'sourceOver':sum(q['sourceRelativeOverPoint1']for q in z),'stockOver':sum(q['stockRelativeOverPoint1']for q in z),'maxSource':max([q['maxSourceAdditionalMm']for q in z],default=0),'maxStock':max([q['maxStockAdditionalMm']for q in z],default=0),'bones':sorted(z,key=lambda q:-q['stockRelativeOverPoint1'])[:5]}),flush=True)
 (O/'bone.json').write_text(json.dumps({'scope':__doc__,'rows':boneRows,'releaseReady':False},indent=2))
# Actual same pose non-adjacent self and intermuscle pairs for three pectorals and original lat.
names=list(body)
for i,name in enumerate(names):
 if name=='v59Lat':continue
 # include every target self, other pectoral once, and original lat.
 for other in [name]+[a for a in names if a=='v59Lat' or names.index(a)>i and a!='v59Lat']:
  x,y=body[name],body[other];F=x['F'];G0=y['F'];self_=name==other
  def pp(a,b):return enumerate_pairs(a[F],b[G0],F if self_ else None,G0 if self_ else None,self_)
  source=pp(x['rest'],y['rest']);stock=pp(x['stock'],y['stock'])
  for k in variants:
   cand=pp(x[k],y.get(k,y['stock']))
   rr={'pair':[name,other],'variant':k,'source':len(source[0]),'stock':len(stock[0]),'candidate':len(cand[0]),'newVsSource':len(cand[0]-source[0]),'newVsStock':len(cand[0]-stock[0]),'newUnresolvedVsSource':len(cand[1]-source[1]),'newUnresolvedVsStock':len(cand[1]-stock[1])}
   pairRows.append(rr);print('FIELD_PAIR',json.dumps(rr),flush=True)
  (O/'pairs.json').write_text(json.dumps({'scope':__doc__,'rows':pairRows,'releaseReady':False},indent=2))
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'boneRows':len(boneRows),'pairRows':len(pairRows),'releaseReady':False},indent=2))
