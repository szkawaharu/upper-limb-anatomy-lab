"""Static 87 degree native pair local separation with hard swept positive
separation-axis guards. Target actual source-separated triangles. Both native
surfaces can move, source fixed pins/seams immutable. Local improvement only;
independent bone/self/other muscle checks needed."""
import numpy as np,json,hashlib,sys,time
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
from fractions import Fraction as Q
import vtk
R=Path('research');D=Path('../../work0730/results');OLD=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
# Read validated original arrays.
p=Path('/tmp/native-lat-field0200');m=json.load(open(p/'manifest.json'))
def read(k):
 f=m['files'][k];b=(p/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());q=np.load(OLD/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Qpos=q['positionsF32'].astype(float)/S;G=q['faces'].astype(int);C=q['classes'];nlat=len(X);xx=np.r_[X,Y];yy=np.r_[L,Qpos];ff=np.r_[F,G+nlat];fixed=np.asarray(sorted(set(fixed)|set((np.flatnonzero(C!=0)+nlat).tolist())),int)
# exact baseline same 5624 witnesses; reuse only after verifying source/pose hashes.
src=json.load(open(D/'combined-guarded-contact0730.json'));r=src['rows'][0];pairs=np.array(r['newPairs'],int);assert len(pairs)==5584;assert H((L*S).astype('<f4').tobytes()).startswith('1d5b1a01')
seedfile=D/'combined-guarded0730.npz';assert H(seedfile.read_bytes())==r['candidateSHA']=='3d2ce41c307e8c159aeb596fa4d8237f228de033fcea773c0bcf6e8531774e08'
original=(yy*S).astype('<f4');patch=np.load(seedfile);baseF32=original.copy();baseF32[patch['index']]=patch['position'];yy=baseF32.astype(float)/S
orig=original;nall=len(xx)
edge=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(xx[edge[:,1]]-xx[edge[:,0]]);Ae=N(np.cross(xx[ff[:,1]]-xx[ff[:,0]],xx[ff[:,2]]-xx[ff[:,0]]))
def axes(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);v=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(v);v=v/np.maximum(ln[:,:,None],1e-30);return np.concatenate([v,-v],1),np.concatenate([ln,ln],1)
def gap(A,B,n):
 o=A[:,0:1];return np.einsum('nvi,nki->nkv',A-o,n).min(2)-np.einsum('nvi,nki->nkv',B-o,n).max(2)
def frame(t):
 e=t[:,1]-t[:,0];e=e/np.maximum(N(e)[:,None],1e-30);n=np.cross(e,t[:,2]-t[:,0]);n=n/np.maximum(N(n)[:,None],1e-30);return np.stack([e,np.cross(n,e),n],2)
def transport(n,base,pose):return np.einsum('nij,nkj,nk->ni',frame(pose),frame(base),n)
def best_axis(a,b):
 n,ln=axes(a,b);g=gap(a,b,n);g[ln<1e-12]=-np.inf;j=g.argmax(1);return n[np.arange(len(j)),j],g[np.arange(len(j)),j]
def source_axis(ia,ib,v):
 a=xx[F[ia]];b=xx[G[ib]+nlat];c=v[F[ia]];d=v[G[ib]+nlat];ref,rg=best_axis(a,b);assert (rg>0).all()
 ra=transport(ref,a,c);rb=transport(ref,b,d);rr=ra+rb;rr/=np.maximum(N(rr)[:,None],1e-30);n,ln=axes(c,d);n=np.concatenate([n,ra[:,None],rb[:,None],rr[:,None]],1);g=gap(c,d,n);g[:,:ln.shape[1]][ln<1e-12]=-np.inf;al=np.einsum('nki,ni->nk',n,rr);g[al<.25]=-np.inf;j=g.argmax(1);return n[np.arange(len(j)),j]
# Same pair exact affected-only audit; source-separated only.
def affected_pairs(z,lf,sf,margin):
 global EPS
 EPS=margin
 A=z[F];B=z[G+nlat];aa=np.flatnonzero(lf);bb=np.flatnonzero(sf);allA=np.flatnonzero(~lf)
 ii=[];jj=[]
 if len(aa):
  for i,j in broad(A[aa],B):ii.extend(aa[i]);jj.extend(j)
 if len(bb):
  for i,j in broad(A[allA],B[bb]):ii.extend(allA[i]);jj.extend(bb[j])
 EPS=1e-7
 return np.asarray(ii,int),np.asarray(jj,int)
def exact_new(z,lf,sf):
 raw=(z*S).astype('<f4');i,j=affected_pairs(z,lf,sf,1e-7);out=set();unc=set()
 for b in range(0,len(i),2000):
  ii=i[b:b+2000];jj=j[b:b+2000];g=sat(z[F[ii]],z[G[jj]+nlat]);ok=g<=EPS
  for a,c in zip(ii[ok],jj[ok]):
   ty,_=classify(raw[F[a]],raw[G[c]+nlat])
   if ty=='separated':continue
   if ty=='degenerate':unc.add((int(a),int(c)));continue
   ty0,_=classify(orig[F[a]]*0+(xx[F[a]]*S).astype('<f4'),(xx[G[c]+nlat]*S).astype('<f4'))
   if ty0=='separated':out.add((int(a),int(c)))
   elif ty0=='degenerate':unc.add((int(a),int(c)))
 return out,unc
def volume(v,f,ctr):
 a=v[f]-ctr;return float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6)
com=[]
for k,f in [(str(k),F[(labels[F]==k).all(1)])for k in (0,7,8,9)]+[('serratus',G+nlat)]:
 c=xx[np.unique(f)].mean(0);com.append((k,f,c,volume(xx,f,c),volume(yy,f,c)))
def metrics(z):
 er=N(z[edge[:,1]]-z[edge[:,0]])/Le;ar=N(np.cross(z[ff[:,1]]-z[ff[:,0]],z[ff[:,2]]-z[ff[:,0]]))/Ae;vo={k:volume(z,f,c)/rv for k,f,c,rv,bv in com};return {'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'volumes':vo}
# Cluster centers with small and moderate cross-plane gaps. Disjoint regional
# candidate search; never claim a combined candidate via independent counts.
a,b=pairs.T;cent=(yy[F[a]].mean(1)+yy[G[b]+nlat].mean(1))*.5
u,gi,ct=np.unique(np.floor(cent/3.5).astype(int),axis=0,return_inverse=True,return_counts=True);rank=np.argsort(-ct);selected=[]
for j in rank:
 if ct[j]<8:break
 c=cent[gi==j].mean(0)
 if any(N(c-x[1])<4 for x in selected):continue
 selected.append((j,c))
 if len(selected)>=14:break
print('regions',[(int(ct[j]),c.tolist())for j,c in selected],flush=True)
res={'scope':__doc__,'baseline':metrics(yy),'rows':[],'releaseReady':False}
def trial(region,center,base,bound,which):
 # two rings from surface pairs; optionally restrict to one material.
 seed=np.r_[F[pairs[gi==region,0]].ravel(),(G[pairs[gi==region,1]]+nlat).ravel()];act=np.zeros(nall,bool);act[seed]=True
 for _ in range(1):act[edge[act[edge].any(1)].ravel()]=True
 act[fixed]=False
 if which=='lat':act[nlat:]=False
 if which=='serr':act[:nlat]=False
 free=np.flatnonzero(act);mp=np.full(nall,-1,int);mp[free]=np.arange(len(free));nv=3*len(free);lf=act[F].any(1);sf=act[G+nlat].any(1);fi=np.flatnonzero(act[ff].any(1));ei=np.flatnonzero(act[edge].any(1));before=np.flatnonzero(lf[a]|sf[b]);print('region',region,which,bound,'free',len(free),'target',len(before),'faces',len(fi),flush=True)
 if len(free)>2000 or len(before)>1500 or not len(before):return
 # Sparse inequality rows; target one slack per pair.
 rr=[];cc=[];vv=[];rhs=[]
 def add(ids,gr,lim,sl=-1):
  row=len(rhs);used=False
  for v,g in zip(ids,gr):
   t=mp[v]
   if t<0:continue
   for d,x in enumerate(g):
    if x:rr.append(row);cc.append(3*t+d);vv.append(float(x));used=True
  if used:
   rhs.append(float(lim))
   if sl>=0:rr.append(row);cc.append(2*nv+sl);vv.append(-1.)
 ti,tj=pairs[before].T;ax=source_axis(ti,tj,base)
 for k,(i,j,n) in enumerate(zip(ti,tj,ax)):
  for va in F[i]:
   for vb in G[j]+nlat:
    add([va,vb],[-n,n],float((base[va]-base[vb])@n)-.002,k)
 # Full prospective swept sphere/AABB guard for the intermuscle pair:
 # if both vertices move, relative displacement <= 2 sqrt(3)*bound.
 disp=2*np.sqrt(3)*bound+.0002;ii,jj=affected_pairs(base,lf,sf,disp);ng=0
 for st in range(0,len(ii),3000):
  i=ii[st:st+3000];j=jj[st:st+3000];ax,g=best_axis(base[F[i]],base[G[j]+nlat]);rp=sat(xx[F[i]],xx[G[j]+nlat]);mask=(g>1e-7)&(g<=disp)&(rp>1e-7)
  for aa0,bb0,n,h in zip(i[mask],j[mask],ax[mask],g[mask]):
   margin=min(float(h)*.2,.0015);av=F[aa0];bv=G[bb0]+nlat;mid=((base[av]@n).min()+(base[bv]@n).max())*.5
   for va in av:add([va],[-n],max(0.,float(base[va]@n-mid)-margin))
   for vb in bv:add([vb],[n],max(0.,float(mid-base[vb]@n)-margin))
   ng+=1
 # Prospective nonadjacent self and inter-sheet guards, all native triangles
 # (including raw existing source intersections: we guard *every* presently
 # separated pair). Shared index pairs tested independently after candidate.
 global EPS
 EPS=disp
 T=base[ff];af=np.flatnonzero(act[ff].any(1));nf=np.flatnonzero(~act[ff].any(1));guardsNative=0
 for ia,ib in [(af,np.arange(len(ff))),(nf,af)]:
  if not len(ia) or not len(ib):continue
  for ii0,jj0 in broad(T[ia],T[ib]):
   ii1=ia[ii0];jj1=ib[jj0];ok=(ii1!=jj1)&~(ff[ii1,:,None]==ff[jj1,None,:]).any((1,2))
   # Pairs with both changed faces were generated twice; one ordering.
   ok&=~(np.isin(ii1,af)&np.isin(jj1,af)&(ii1>jj1))
   # Different lat/serr pairs already guarded above; no duplicate.
   ok&=((ii1<len(F))==(jj1<len(F)))
   ii1=ii1[ok];jj1=jj1[ok]
   for st in range(0,len(ii1),3000):
    i=ii1[st:st+3000];j=jj1[st:st+3000];ax,g=best_axis(T[i],T[j]);mask=(g>1e-7)&(g<=disp)
    for a0,b0,n,h in zip(i[mask],j[mask],ax[mask],g[mask]):
     va=ff[a0];vb=ff[b0];mid=((base[va]@n).min()+(base[vb]@n).max())*.5;margin=min(float(h)*.2,.0015)
     for u in va:add([u],[-n],max(0.,float(base[u]@n-mid)-margin))
     for u in vb:add([u],[n],max(0.,float(mid-base[u]@n)-margin))
     guardsNative+=1
 EPS=1e-7
 # Shape linearized bounds, local small trust and exact backtracking.
 t=base[ff[fi]];cr=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar=N(cr)/Ae[fi];nn=cr/np.maximum(N(cr)[:,None],1e-30);gr=np.stack([np.cross(t[:,1]-t[:,2],nn),np.cross(t[:,2]-t[:,0],nn),np.cross(t[:,0]-t[:,1],nn)],1)/Ae[fi,None,None]
 for ids,d,x in zip(ff[fi],gr,ar):add(ids,d,max(0,1.9999-x));add(ids,-d,max(0,x-.5001))
 e=edge[ei];ev=base[e[:,1]]-base[e[:,0]];er=N(ev)/Le[ei];eg=ev/(np.maximum(N(ev)[:,None],1e-30)*Le[ei,None])
 for ids,d,x in zip(e,eg,er):
  add(ids,np.stack([-d,d]),max(0,1.9999-x));add(ids,np.stack([d,-d]),max(0,x-.5001))
 for ia,ib in e:
  for w in np.eye(3):add([ia,ib],[w,-w],.065);add([ia,ib],[-w,w],.065)
 # First-order volume band with conservative margin. No new pins.
 for k,f,c,rv,bv in com:
  t=f[act[f].any(1)]
  if not len(t):continue
  r=base[t]-c;vg=np.zeros((nall,3))
  for j in range(3):np.add.at(vg,t[:,j],np.cross(r[:,(j+1)%3],r[:,(j+2)%3])/(6*rv))
  rat=volume(base,f,c)/rv;add(free,vg[free],max(0,1.04999-rat));add(free,-vg[free],max(0,rat-.95001))
 for k in range(nv):
  for s in [1,-1]:rr.extend([len(rhs)]*2);cc.extend([k,nv+k]);vv.extend([s,-1]);rhs.append(0.)
 M=coo_matrix((vv,(rr,cc)),shape=(len(rhs),2*nv+len(before))).tocsr()
 print('LP',M.shape,'guardPairs',ng,'native',guardsNative,flush=True)
 opt=linprog(np.r_[np.zeros(nv),np.full(nv,.1),np.full(len(before),35.)],A_ub=M,b_ub=np.asarray(rhs),bounds=[(-bound,bound)]*nv+[(0,None)]*nv+[(0,None)]*len(before),method='highs',options={'time_limit':25})
 if not opt.success:
  print('LP FAIL',opt.message,flush=True);return
 # Exact Float32 shape backtrack (common scale preserves linear pair guards).
 oldset,oldunc=exact_new(base,lf,sf);assert not oldunc;best=None
 for amp in [1.,.75,.5,.25,.125]:
  z=base.copy();z[free]+=opt.x[:nv].reshape(-1,3)*amp;raw=(z*S).astype('<f4');assert np.array_equal(raw[fixed],orig[fixed]);z=raw.astype(float)/S;g=metrics(z)
  if g['edgeBad'] or g['faceBad'] or any(not .95<=v<=1.05 for v in g['volumes'].values()):continue
  new,unc=exact_new(z,lf,sf);added=new-oldset;removed=oldset-new
  row={'region':int(region),'which':which,'bound':bound,'amp':amp,'target':len(before),'guardPairs':ng,'nativeGuardPairs':guardsNative,'before':len(oldset),'after':len(new),'removed':len(removed),'added':len(added),'uncertain':len(unc),'metrics':g,'maxMoveMm':float(N(z-base).max())}
  print('TRIAL',row,flush=True);res['rows'].append(row)
  if len(added)==len(unc)==0 and len(removed)>0:
   if best is None or len(removed)>best[0]:best=(len(removed),raw,row)
  if best is not None:break
 if best:
  _,raw,row=best;I=np.flatnonzero((raw!=orig).any(1));p=D/f'frontier2-{region}-{which}-{bound}0730.npz';np.savez_compressed(p,index=I.astype('<u4'),position=raw[I],latCount=nlat);row.update({'file':p.name,'sha':H(p.read_bytes())});print('CAND',row,flush=True)
 (D/'frontier2-pair-0730.json').write_text(json.dumps(res,indent=2))
for j,c in selected:
 for bound in [.10,.18]:
  trial(j,c,yy,bound,'both')
