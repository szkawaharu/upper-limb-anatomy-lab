"""Full four native lat charts 86° restored correction: static vertex, edge
midpoint, and face centroid samples vs all 82 pinned bone structures.
Dense affected-face 1/32° time and 1/32 barycentric diagnostic separate.
Not a continuum bone proof, no release."""
from pathlib import Path
src=Path('research/lat86-replay0330.py').read_text();exec(compile(src,'exact replay','exec'))
import re
atlas=json.load(open('/tmp/atlas-receipt0330.json'));ids={v['id']:v for v in atlas['verified']};assert atlas['allPassed']
html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
bs=[(k,fn,rigs[86][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
bs.extend((e['id'],e['file'],identity)for e in man)
Y86=f32(corrected(86));Y0=f32(point(86));ffall=[];remap=np.full(len(source['X']),-1,int);remap[idx]=np.arange(len(idx))
for chart in [0,7,8,9]:
 f=Ffull[(labels[Ffull]==chart).all(1)];ffall.append(remap[f])
Fall=np.concatenate(ffall);assert len(Fall)==227940 and (Fall>=0).all()
E=np.unique(np.sort(Fall[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);assert len(E)==341910
def samples(x):return np.concatenate([x,x[E].mean(1),x[Fall].mean(1)])
Q0=samples(X);Q1=samples(Y86);Qb=samples(Y0);aff=(Q1!=Qb).any(1);rows=[]
for name,fn,rig in bs:
 z=(AT/fn).read_bytes();q=ids[fn[:-4]];assert H(z)==q['sha256'] and hashlib.sha1(f'blob {len(z)}\0'.encode()+z).hexdigest()==q['gitBlobSha1'];bone=Bone(fn,rig)
 # Given one bone's AABB, only points in its closed bounding box can be interior.
 # Signed distance for rest/current only on relevant points; no shape changes.
 back=bone.back(Q1);ok=((back>=bone.lo-1e-8)&(back<=bone.hi+1e-8)).all(1);p=np.flatnonzero(ok)
 ex=np.maximum(-bone.signed(Q1[p],True,.5),0)-np.maximum(-bone.signed(Q0[p],False,.5),0)
 changed=np.flatnonzero(aff);oldD=np.maximum(-bone.signed(Qb[changed],True,.5),0)-np.maximum(-bone.signed(Q0[changed],False,.5),0)
 newD=np.maximum(-bone.signed(Q1[changed],True,.5),0)-np.maximum(-bone.signed(Q0[changed],False,.5),0)
 row={'bone':name,'sampleCount':len(Q1),'insideAabb':len(p),'overPoint1':int((ex>.1).sum()),'maxExtra':float(max(ex.max(initial=0),0)),'oldAffectedOverPoint1':int((oldD>.1).sum()),'newAffectedOverPoint1':int((newD>.1).sum()),'maxNewAffected':float(max(newD.max(initial=0),0))}
 rows.append(row);print(json.dumps(row),flush=True)
 (out/'late-bones-static0330.json').write_text(json.dumps({'scope':__doc__,'deltaSHA':result['deltaSHA'],'rows':rows,'releaseReady':False},indent=2))
dense=[]
for a in [86+i/32 for i in range(25)]:
 bone=Bone('FMA23130.stl',rigs[a]['humerus']);p=np.einsum('bq,fqj->fbj',coord,X[ff]).reshape(-1,3);z=np.einsum('bq,fqj->fbj',coord,f32(corrected(a))[ff]).reshape(-1,3)
 d=np.maximum(-bone.signed(z,True,.5),0)-np.maximum(-bone.signed(p,False,.5),0);dense.append({'angle':a,'samples':len(d),'maxExtra':float(d.max()),'overPoint1':int((d>.1).sum())})
 print('dense',dense[-1],flush=True)
r={'scope':__doc__,'deltaSHA':result['deltaSHA'],'boneCount':len(rows),'samplesPerBone':len(Q1),'overPoint1':sum(x['overPoint1']for x in rows),'maxExtra':max(x['maxExtra']for x in rows),'denseMax':max(x['maxExtra']for x in dense),'denseOverPoint1':sum(x['overPoint1']for x in dense),'rows':rows,'dense':dense,'releaseReady':False}
(out/'late-bones-static0330.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k not in ['rows','dense']},flush=True)
