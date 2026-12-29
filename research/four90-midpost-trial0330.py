"""Research-only static 90° mid/post joint contact trial. Preserve original pins,
use explicit projected separation rows and shape-band constraints; verify
against source-relative triangle pairs and exact F32 rounding. No publication."""
from pathlib import Path
src=Path('research/four90-pair0330.py').read_text()
exec(compile(src[:src.index("res={'scope'")],'pair helper','exec'))
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from direct_sat_contact_v077 import candidate_axes,projection_gap
X,Y,F,C=reg['mid'];U,V,G,K=reg['post']
P=[Y,V];X0=[X,U];faces=[F,G];fixed=[C,K]
base=pair(X[F],U[G]);p0=pair(Y[F],V[G]);witness=sorted(p0[0]-base[0]);assert len(witness)==139
def metric(x,y,f):
 edges=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 e0=N(x[edges[:,1]]-x[edges[:,0]]);e1=N(y[edges[:,1]]-y[edges[:,0]])
 a0=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));a1=N(np.cross(y[f[:,1]]-y[f[:,0]],y[f[:,2]]-y[f[:,0]]))
 e=e1/e0;t=a1/a0
 def vol(q):
  q=q-q.mean(0);return float(np.einsum('ij,ij->i',q[f[:,0]],np.cross(q[f[:,1]],q[f[:,2]])).sum()/6)
 return {'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(t.min()),float(t.max())],'edgeBad':int(((e<.5-1e-7)|(e>2+1e-7)).sum()),'areaBad':int(((t<.5-1e-7)|(t>2+1e-7)).sum()),'volumeRatio':vol(y)/vol(x)}
def allmetric(p):return [metric(x,y,f)for x,y,f in zip(X0,p,faces)]
baseline=allmetric(P);print('baseline metric',baseline,flush=True)
# Build neighborhood of all witnesses, plus two topological rings for continuity.
adj=[]
for f,n in zip(faces,[len(Y),len(V)]):
 e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);q=[set() for _ in range(n)]
 for i,j in e:q[i].add(j);q[j].add(i)
 adj.append(q)
def active_for(w):
 verts=[]
 for k in range(2):
  core=set(faces[k][[p[k] for p in w]].ravel().tolist());z=set(core)
  for _ in range(2):z|=set(v for a in z for v in adj[k][a])
  verts.append(sorted(v for v in z if not fixed[k][v]))
 return verts
def solve(w,trust,margin=.001):
 active=active_for(w);key=[(k,v,d)for k in range(2) for v in active[k] for d in range(3)];lookup={x:i for i,x in enumerate(key)};n=len(key);nw=len(w)
 # x in [-trust,+trust], auxiliary absolute displacement and witness slack.
 # Prefer low slack, then small correction and local smoothing.
 rows=[];cols=[];data=[];rhs=[]
 def add(terms,b):
  row=len(rhs);rhs.append(float(b))
  for i,v in terms.items():
   if abs(v)>1e-14:rows.append(row);cols.append(i);data.append(float(v))
 def vec(k,v,coef,terms):
  for d,c in enumerate(coef):
   i=lookup.get((k,int(v),d))
   if i is not None:terms[i]=terms.get(i,0)+c
 for i in range(n):add({i:1,n+i:-1},0);add({i:-1,n+i:-1},0)
 gaplist=[]
 for j,(a,b) in enumerate(w):
  fa,fb=F[a],G[b];A=Y[fa];B=V[fb]
  # Select axis by maximum minimum gap, with fixed-aware available support
  # as tie/secondary criterion. Explore current geometry; never change pins.
  axes=candidate_axes(A,B);scores=[]
  for z in axes:
   d=B@z;g=A@z;need=margin-(d[None,:]-g[:,None])
   support=trust*np.abs(z).sum()*((~C[fa])[:,None].astype(int)+(~K[fb])[None,:].astype(int))
   worst=np.maximum(need-support,0).max();raw=need.max()
   scores.append((float(worst),float(raw),float(np.maximum(need,0).sum()),tuple(z),z))
  z=min(scores,key=lambda q:q[:4])[-1];gaplist.append(projection_gap(A,B,z))
  for i,v in enumerate(fa):
   for l,u in enumerate(fb):
    terms={2*n+j:-1};vec(0,v,z,terms);vec(1,u,-z,terms);add(terms,float((B[l]-A[i])@z-margin))
 # Linearized edge/area bands, with a tiny reserve to avoid rounding failure.
 # Already invalid source ratios are not silently redefined: preserve at least
 # current value and report full exact metrics after the step.
 for k in range(2):
  f=faces[k];p=P[k];x=X0[k];av=set(active[k]);affected=np.flatnonzero(np.isin(f,list(av)).any(1));ff=f[affected]
  edges=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
  for i,j in edges:
   d=p[j]-p[i];l=N(d);l0=N(x[j]-x[i]);z=d/l;terms={};vec(k,j,z,terms);vec(k,i,-z,terms)
   lo=min(.5001*l0,l);hi=max(1.9999*l0,l)
   add(terms,hi-l);add({i:-v for i,v in terms.items()},l-lo)
  for f0 in ff:
   a,b,c=p[f0];e=b-a;d=c-a;cr=np.cross(e,d);l=N(cr);a0,b0,c0=x[f0];l0=N(np.cross(b0-a0,c0-a0));z=cr/l
   # derivative of doubled triangle area
   gb=np.cross(d,z);gc=np.cross(z,e);ga=-gb-gc
   terms={}
   for v,g in zip(f0,[ga,gb,gc]):vec(k,v,g,terms)
   lo=min(.5001*l0,l);hi=max(1.9999*l0,l)
   add(terms,hi-l);add({i:-v for i,v in terms.items()},l-lo)
 dim=2*n+nw;mat=coo_matrix((data,(rows,cols)),shape=(len(rhs),dim)).tocsr()
 cost=np.r_[np.zeros(n),np.ones(n)*.02,np.ones(nw)*50]
 bounds=[(-trust,trust)]*n+[(0,trust)]*n+[(0,None)]*nw
 ans=linprog(cost,A_ub=mat,b_ub=rhs,bounds=bounds,method='highs',options={'time_limit':90})
 if not ans.success:return None,{'status':str(ans.message),'trust':trust,'vars':dim,'constraints':len(rhs)}
 z=[p.copy() for p in P]
 for (k,v,d),val in zip(key,ans.x[:n]):z[k][v,d]+=val
 # Compare exact displayed F32, not higher precision unshown candidate.
 z=[(p*S).astype('<f4').astype(float)/S for p in z]
 for k in range(2):assert np.array_equal(z[k][fixed[k]],P[k][fixed[k]])
 info={'trust':trust,'activeCounts':list(map(len,active)),'vars':dim,'constraints':len(rhs),'slackMax':float(ans.x[2*n:].max()),'slackSum':float(ans.x[2*n:].sum()),'gapMin':float(min(gaplist)),'maxMoves':[float(N(a-b).max())for a,b in zip(z,P)]}
 return z,info
out={'scope':__doc__,'receipt':str(O/'receipt.json'),'baselineMetrics':baseline,'base':{'rest':len(base[0]),'pose':len(p0[0]),'new':len(witness)},'trials':[],'releaseReady':False}
for trust in [.015,.035,.065,.10]:
 start=time.monotonic();z,info=solve(witness,trust)
 if z is not None:
  q=pair(z[0][F],z[1][G]);m=allmetric(z)
  info.update({'new':len(q[0]-base[0]),'pose':len(q[0]),'newlyIntroducedRelativePose':len(q[0]-p0[0]),'uncertain':len(q[1]),'metrics':m,'shapeCountsNoWorse':all(a['edgeBad']<=b['edgeBad'] and a['areaBad']<=b['areaBad'] for a,b in zip(m,baseline))})
  changes={}
  for k,name in enumerate(['mid','post']):
   ix=np.flatnonzero((z[k]!=P[k]).any(1));changes[name+'Index']=ix.astype('<u4');changes[name+'Position']=(z[k][ix]*S).astype('<f4')
  file=O/f'trial-{trust:.3f}.npz';np.savez_compressed(file,**changes);info['deltaSHA']=H(file.read_bytes())
 info['seconds']=round(time.monotonic()-start,2);out['trials'].append(info);print(json.dumps(info),flush=True);(O/'midpost-trials.json').write_text(json.dumps(out,indent=2))
