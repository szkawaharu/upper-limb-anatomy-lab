"""Research static exact four candidate meshes against 13 stock right-side muscles
and edge-only mid/post trial. Source-relative triangle identity, not clinical
or continuous material/volume qualification. No product change."""
from pathlib import Path
s=Path('research/four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'pair helper','exec'))
A=Path('/tmp/stock90-0330');assert H(Path('/tmp/stock90-0330.zip').read_bytes())=='47f1d430a5198b7ae301cf644fbdd33b22d4ff17ea025a938fe1b46e4a59ef80'
r=json.loads((A/'receipt.json').read_text());assert r['complete'];poser=next(x for x in r['poses'] if x['fullPose']['elev']==90);assert poser['bones']==cfg['rig'] and len(poser['rows'])==17
stock={}
def arr(row,k,dtype):
 z=(A/row[k]['file']).read_bytes();assert H(z)==row[k]['sha'] and len(z)==row[k]['bytes'];return np.frombuffer(z,dtype)
for row in poser['rows']:
 x=arr(row,'rest','<f4').reshape(-1,3).astype(float)/S;y=arr(row,'positions','<f4').reshape(-1,3).astype(float)/S;f=arr(row,'faces','<u4').reshape(-1,3).astype(int)
 stock[row['id']]=(x,y,f)
names={'mid':'v60DeltMid','post':'v60DeltPost','trap':'v59TrapUpper','lat':'v59Lat'}
other={k:v for k,v in stock.items() if k not in names.values()};assert len(other)==13
delta=O/'edge-guarded-delta0330.npz';assert H(delta.read_bytes())=='6129cc8155feaedf155ca333f52d8570103eb3506411c138455ac2464051780d';d=np.load(delta);cand={}
for k in ['mid','post']:
 x,y,f,c=reg[k];z=y.copy();ix=d[k+'Index'];assert not c[ix].any();z[ix]=d[k+'Position'].astype(float)/S;assert np.array_equal(z[c],y[c]);cand[k]=(z,np.flatnonzero(np.isin(f,ix).any(1)))
def selpairs(A,B,ia,ib,filter_shared=False,fa=None,fb=None):
 # Compare only rows from locally changed faces. Map indices back to source.
 h=set();u=set();num=0;shared=0
 for i,j in broad(A,B):
  if filter_shared:
   ok=ia[i]!=ib[j];i,j=i[ok],j[ok];ok=~(fa[ia[i],:,None]==fb[ib[j],None,:]).any((1,2));shared+=int((~ok).sum());i,j=i[ok],j[ok]
  num+=len(i)
  for v in range(0,len(i),3000):
   a=i[v:v+3000];b=j[v:v+3000];g=sat(A[a],B[b]);hit=g<=EPS
   for i0,j0,ta,tb in zip(a[hit],b[hit],A[a[hit]],B[b[hit]]):
    x,y=int(ia[i0]),int(ib[j0]);k=tuple(sorted((x,y))) if filter_shared else (x,y)
    if min(N(np.cross(ta[1]-ta[0],ta[2]-ta[0])),N(np.cross(tb[1]-tb[0],tb[2]-tb[0])))<1e-10:u.add(k);continue
    if tri(*ta.tolist(),*tb.tolist()):h.add(k)
    else:u.add(k)
 return h,u,num,shared
out={'scope':__doc__,'stockArtifact':18059720821,'stockArchiveSHA':'47f1d430a5198b7ae301cf644fbdd33b22d4ff17ea025a938fe1b46e4a59ef80','deltaSHA':H(delta.read_bytes()),'fourBaseline':[],'edgeTrial':[],'self':[],'releaseReady':False}
old=(O/'wholebody0330.json').read_bytes();assert H(old)=='875db91bd8b24649fceb48177ffc03508027b698e6ec7aeeb034c9f32422d463';prior=json.loads(old);assert prior['complete'] and len(prior['fourBaseline'])==52;out['fourBaseline']=prior['fourBaseline'];out['reusedIdenticalBaselineSHA']=H(old)
def save(): (O/'wholebody-guarded0330.json').write_text(json.dumps(out,indent=2))
for k,(x,y,f,c) in reg.items():
 for n,(u,v,g) in other.items():
  if k in cand:
   z,cf=cand[k];idx=np.arange(len(g));b=selpairs(y[f[cf]],v[g],cf,idx);a=selpairs(z[f[cf]],v[g],cf,idx);i={'muscle':k,'other':n,'affectedFaces':len(cf),'originalAffected':len(b[0]),'trialAffected':len(a[0]),'newRelativePose':len(a[0]-b[0]),'removedRelativePose':len(b[0]-a[0]),'newUncertain':len(a[1]-b[1])};out['edgeTrial'].append(i)
  save()
# Internal and cross-native pairs, only changed face sets. Use full pair for
# mid/post, trap/lat unchanged cross pairs from prior receipt.
for k,(z,cf) in cand.items():
 x,y,f,c=reg[k];i=np.arange(len(f));b=selpairs(y[f[cf]],y[f],cf,i,True,f,f);a=selpairs(z[f[cf]],z[f],cf,i,True,f,f)
 rr={'muscle':k,'affectedFaces':len(cf),'baseNonadjacentSelf':len(b[0]),'candidateNonadjacentSelf':len(a[0]),'newRelativePose':len(a[0]-b[0]),'removedRelativePose':len(b[0]-a[0]),'newUncertain':len(a[1]-b[1]),'sharedVertexExcluded':True};out['self'].append(rr);print(json.dumps(rr),flush=True)
 for n in ['trap','lat']:
  u,v,g,_=reg[n];i=np.arange(len(g));b=selpairs(y[f[cf]],v[g],cf,i);a=selpairs(z[f[cf]],v[g],cf,i)
  rr={'muscle':k,'other':n,'affectedFaces':len(cf),'originalAffected':len(b[0]),'trialAffected':len(a[0]),'newRelativePose':len(a[0]-b[0]),'removedRelativePose':len(b[0]-a[0]),'newUncertain':len(a[1]-b[1])};out['edgeTrial'].append(rr)
 save()
out['complete']=len(out['fourBaseline'])==52 and len(out['edgeTrial'])==30 and len(out['self'])==2;save();assert out['complete']
print('summary',sum(x['new'] for x in out['fourBaseline']),sum(x['newRelativePose'] for x in out['edgeTrial']),sum(x['newRelativePose'] for x in out['self']),flush=True)
