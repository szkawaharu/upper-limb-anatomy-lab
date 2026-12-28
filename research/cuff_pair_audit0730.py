"""Source-derived cuff static posed triangle intersections; counts across different tessellations not directly comparable.
Exact candidate-vs-source self comparison; per-neighbor intersection face area and counts. Unresolved separate."""
from pathlib import Path as P
import numpy as np,json,hashlib,sys
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');S=P('recovery1229-0430/p53');s=.00555
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
R=json.load(open(A/'receipt.json'));Q=json.load(open(S/'receipt.json'));states=json.load(open(D/'source-bind-audit.json'))
names=['supraspinatus','infraspinatus','teresMinor','teresMajor']
names=names if len(sys.argv)<2 else sys.argv[1].split(',')
def actual(e,name):
 f=next(x for x in R['frames']if x['elev']==e);q=next(x for x in f['rows']if x['name']==name)
 a=(A/f'{e}-{name}-positions.f32').read_bytes();b=(A/f'{e}-{name}-faces.u32').read_bytes();assert H(a)==q['positionsSHA'] and H(b)==q['facesSHA'] and q['uploadExact'];return np.frombuffer(a,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(b,'<u4').reshape(-1,3).astype(int)
def atlas(e,q):
 a=(S/q['positions']['file']).read_bytes();b=(S/q['faces']['file']).read_bytes();assert H(a)==q['positions']['sha'] and H(b)==q['faces']['sha'];return np.frombuffer(a,'<f4').reshape(-1,3).astype(float)/s,np.frombuffer(b,'<u4').reshape(-1,3).astype(int)
def candidate(e,name):
 z=np.load(D/f'{name}-source.npz');F=z['faces'];assert np.array_equal(F,np.fromfile(D/f'{name}-faces.u32','<u4').reshape(-1,3))
 p=(D/f'{e}-{name}-harmonic-dqs.f32').read_bytes();r=next(x for x in states['rows']if x['name']==name and x['method']=='harmonic-dqs'and x['elev']==e);assert r['positionsSHA']==H(p)
 return np.frombuffer(p,'<f4').reshape(-1,3).astype(float)/s,F
def area(A):
 return norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]))/2
def rec(P,Q,self_=False):
 V,F=P;W,G=Q
 if not (((V.min(0)<=W.max(0))&(W.min(0)<=V.max(0))).all()):return {'pairs':0,'uncertain':0,'targetFaceArea':0,'neighborFaceArea':0,'targetFaces':0,'neighborFaces':0,'hits':[],'unknown':[]}
 a=V[F];b=W[G];h,u,n=enumerate_pairs(a,b,F,G,self_)
 i=np.array(sorted({i for i,j in h}),dtype=int);j=np.array(sorted({j for i,j in h}),dtype=int)
 return {'pairs':len(h),'uncertain':len(u),'targetFaceArea':float(area(a[i]).sum()),'neighborFaceArea':float(area(b[j]).sum()),'targetFaces':len(i),'neighborFaces':len(j),'hits':sorted(h),'unknown':sorted(u)}
def combine(A,B):
 v,f=A;w,g=B;return np.r_[v,w],np.r_[f,g+len(v)]
def short(r):return {k:v for k,v in r.items() if k not in ['hits','unknown']}
out=[]
for e in [0,101]:
 fr=next(x for x in R['frames']if x['elev']==e);qa=next(x for x in Q['source']if x['elev']==e);assert fr['meta']['bones']==qa['meta']['bones'] and fr['meta']['fullPose']==qa['meta']['fullPose']
 parts={q['name']:actual(e,q['name']) for q in fr['rows']};atlasParts={q['id']:atlas(e,q) for q in qa['rows']};C={n:candidate(e,n)for n in names}
 for name in names:
  z=np.load(D/f'{name}-source.npz');stock=combine(parts[name],parts['tendon'+name[0].upper()+name[1:]])
  baseline={};source=(z['source'],z['faces'])
  self0=rec(source,source,True);self1=rec(C[name],C[name],True);selfNew=set(map(tuple,self1['hits']))-set(map(tuple,self0['hits']));selfUnknown=set(map(tuple,self1['unknown']))-set(map(tuple,self0['unknown']))
  row={'elev':e,'name':name,'sourceSelf':short(self0),'candidateSelf':short(self1),'newSelf':len(selfNew),'newSelfUnresolved':len(selfUnknown),'newSelfPairs':sorted(selfNew),'newSelfUnresolvedPairs':sorted(selfUnknown),'rows':[]}
  print(json.dumps({k:v for k,v in row.items()if k not in ('rows','newSelfPairs','newSelfUnresolvedPairs')}),flush=True)
  for part,(V,F) in {**parts,**atlasParts}.items():
   if part in (name,'tendon'+name[0].upper()+name[1:]):continue
   b=rec(stock,(V,F));r=rec(C[name],(V,F))
   if not any([b['pairs'],r['pairs'],b['uncertain'],r['uncertain']]):continue
   a={'part':part,'stock':short(b),'candidate':short(r),'candidatePairs':r['hits'],'candidateUnresolved':r['unknown']};row['rows'].append(a)
  # Compare source topology with simultaneous source-derived neighbors (candidate same source masks).
  row['sourcePeers']=[]
  for n,VF in C.items():
   if n==name:continue
   u=np.load(D/f'{n}-source.npz');b=rec(source,(u['source'],u['faces']));c=rec(C[name],VF)
   new=set(map(tuple,c['hits']))-set(map(tuple,b['hits']));unknown=set(map(tuple,c['unknown']))-set(map(tuple,b['unknown']))
   row['sourcePeers'].append({'name':n,'source':short(b),'candidate':short(c),'new':len(new),'newUnknown':len(unknown),'newPairs':sorted(new),'newUnresolved':sorted(unknown)})
  print(json.dumps({'elev':e,'name':name,'pairRows':len(row['rows']),'stockCrossings':sum(x['stock']['pairs']for x in row['rows']),'candidateCrossings':sum(x['candidate']['pairs']for x in row['rows']),'neighborArea':sum(x['candidate']['neighborFaceArea']for x in row['rows']),'stockNeighborArea':sum(x['stock']['neighborFaceArea']for x in row['rows']),'top':[(x['part'],x['stock']['pairs'],x['candidate']['pairs'])for x in sorted(row['rows'],key=lambda x:-x['candidate']['pairs'])[:8]],'sourcePeers':[{k:v for k,v in x.items()if k not in ('newPairs','newUnresolved')}for x in row['sourcePeers']]}),flush=True)
  out.append(row);(D/'pair-audit.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
