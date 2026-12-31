"""Source-supported high-elevation soft ray alignment refinement.
No forced coverage, no new attachment, no accepted release. Preserve
actual original rigid owner pins and all material constraints, no new
source bone-depth violations relative to seed, reject proxy worsening.
The visual target is bone-local transport of existing free source
material points, not a clinical attachment or occlusion goal."""
from pathlib import Path
q=Path('research/20261231-1400/trap-neighbor-tangent1400.py').read_text()
i=q.index("exec(compile(s,'trap-neighbor-tangent','exec'))")
extra=r"""
s=s.replace("tag=seed+'-neighbor'","tag=seed+'-rayfit1430'")
k=s.index('def metrics(Y,grad=False):')
a='''
ray=json.load(open(D/'actual-trap-result/high-ray1430.json'));vs=[]
for row in ray['witnesses']:
 if row['angle']!=135 or row['bone']!='clavicle' or not row['actualPixelSupports']:continue
 if row['kind']=='newlyExposed' and row['sourceFirstMm'] is not None and row['sourceFirstMm']<=20 and not any(row['sourceOwners']):
  vs.append(('exposed',row['sourcePointMm'],row['transportTargetMm']))
 elif row['kind']=='newlyCovered' and not any(row['candidateParentOwners']) and np.linalg.norm(np.asarray(row['candidateSourceMm'])-row['sourceBonePointMm'])<=20:
  p=np.asarray(row['candidateSourceMm']);vs.append(('coveredNear',p.tolist(),t.transform(p[None])[0].tolist()))
# Deterministically average subpixel ray samples within 1mm source voxel
# independently by category; no point treated as anatomical pin.
vmap={}
for typ,p,q in vs:vmap.setdefault((typ,*np.floor(np.asarray(p)).astype(int)),[]).append((p,q))
rv=[];rt=[];kind=[]
for ky,values in sorted(vmap.items()):
 rv.append(np.mean([x[0]for x in values],axis=0));rt.append(np.mean([x[1]for x in values],axis=0));kind.append(ky[0])
rv=np.asarray(rv);rt=np.asarray(rt);rj,rw=g.weights(rv,lo,n,h);kind=np.asarray(kind);massRay=np.where(kind=='exposed',800./max(1,(kind=='exposed').sum()),200./max(1,(kind=='coveredNear').sum()))
print('source ray target count',len(vs),'unique source bins',len(rv),'exposed',int((kind=='exposed').sum()),'near covered',int((kind=='coveredNear').sum()),flush=True)
def rayMetric(Y,grad=False):
 pred=np.einsum('ij,ijk->ik',rw,Y[rj]);d=pred-rt;val=float(np.sum(massRay[:,None]*d*d))
 q={'fitLoss':val,'rmsMm':float(np.sqrt(val/1000)), 'exposedRmsMm':float(np.sqrt(np.mean(np.sum(d[kind=='exposed']**2,axis=1)))),'nearCoveredRmsMm':float(np.sqrt(np.mean(np.sum(d[kind=='coveredNear']**2,axis=1))))}
 return (q,scatter(rj,rw,2*massRay[:,None]*d))if grad else q
'''
s=s[:k]+a+s[k:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl+30*contactLoss","if grad:rRay,G=rayMetric(Y,True);GG+=2.0*G/12\n else:rRay=rayMetric(Y)\n loss=12*sum(x['loss']for x in rows)+.6*fl+30*contactLoss+2.0*rRay['fitLoss']")
s=s.replace("'contactProxyLoss':contactLoss,'loss':loss","'contactProxyLoss':contactLoss,'rayFit':rRay,'loss':loss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']:","and v['contactProxyLoss']<=q['contactProxyLoss']+1e-7 and v['rayFit']['fitLoss']<q['rayFit']['fitLoss']-1e-7:")
s=s.replace("'contact',round(v['contactProxyLoss'],3),'trust'","'contact',round(v['contactProxyLoss'],3),'ray',round(v['rayFit']['rmsMm'],3),'trust'")
s=s.replace("time.time()-ts>300","time.time()-ts>480")
exec(compile(s,'trap-ray-aligned-tangent','exec'))
"""
exec(compile(q[:i]+extra,'trap-ray-fit','exec'))
