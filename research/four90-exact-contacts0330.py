"""Rational exact classification of stored F32 triangles, including
shared-vertex/edge self-contact beyond intended simplex. For changed faces
only; no clinical, material, or continuous certification."""
from pathlib import Path
s=Path('research/four90-wholebody-guarded0330.py').read_text()
exec(compile(s[:s.index("out={'scope'")],'wholebody helper','exec'))
from fractions import Fraction as Q
from collections import Counter
s2=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s2[s2.index('def add('):s2.index('# Reuse original source')],'rational helper','exec'))
r={'scope':__doc__,'deltaSHA':H(delta.read_bytes()),'sharedSelf':[],'midpostNew':[],'releaseReady':False}
for k,(z,cf) in cand.items():
 x,y,f,c=reg[k];byv=[[]for _ in range(len(x))]
 for j,ff in enumerate(f):
  for v in ff:byv[v].append(j)
 pairs=set()
 for j in cf:
  for v in f[j]:
   for m in byv[v]:
    if m!=j:pairs.add(tuple(sorted((int(j),int(m)))))
 def diagnose(y):
  y=(y*S).astype('<f4');out={};counts=Counter()
  for i,j in sorted(pairs):
   a,b=f[i],f[j];common=set(a)&set(b);t,l=classify(y[a],y[b]);counts[t]+=1
   expected=Q(0)
   if len(common)==2:
    u,v=map(lambda i:exact([y[i]])[0],sorted(common));expected=norm2(sub(u,v))
   bad=(t=='degenerate' or t=='area' or len(common)==1 and t=='segment' or len(common)==2 and (t!='segment' or l!=expected) or len(common)>2)
   if bad:out[(i,j)]=(t,float(l),len(common))
  return out,counts
 b,bc=diagnose(y);a,ac=diagnose(z);row={'muscle':k,'adjacentPairs':len(pairs),'baselineTypes':dict(bc),'trialTypes':dict(ac),'baselineBeyondSimplex':len(b),'trialBeyondSimplex':len(a),'newBeyondSimplex':len(a.keys()-b.keys()),'removedBeyondSimplex':len(b.keys()-a.keys()),'newPairs':[list(p)for p in sorted(a.keys()-b.keys())]}
 r['sharedSelf'].append(row);print(json.dumps(row),flush=True)
x,y,f,c=reg['mid'];u,v,g,d=reg['post']
zz=cand['mid'][0];vv=cand['post'][0]
w=np.load(O/'mid-post-pairs.npz')['new'];rows=[]
for i,j in w:
 p,l=classify(x[f[i]],u[g[j]]);a,b=classify((zz[f[i]]*S).astype('<f4'),(vv[g[j]]*S).astype('<f4'))
 rows.append({'faces':[int(i),int(j)],'rest':p,'posed':a,'lengthMm':float(np.sqrt(float(b))/S) if a=='segment' else None,'bothFreeCounts':[int((~c[f[i]]).sum()),int((~d[g[j]]).sum())]})
r['midpostNew']=rows;r['midpostExactTypes']=dict(Counter(x['rest']+'->'+x['posed']for x in rows));r['largestIntersectionSegments']=sorted((x for x in rows if x['lengthMm'] is not None),key=lambda x:x['lengthMm'],reverse=True)[:12];print(r['midpostExactTypes'],r['largestIntersectionSegments'][:3],flush=True)
(O/'exact-contacts0330.json').write_text(json.dumps(r,indent=2))
