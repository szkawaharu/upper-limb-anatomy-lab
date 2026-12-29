"""Conservative numerical fixed-axis enclosure of changed-face nonadjacent
self pairs for the 87–90° candidate. Original free linear chords, analytic
clavicle pins, Float32 rounding envelope; not formally directed-rounded and
not shared-simplex, bone, other-muscle or release qualification."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
S=.00555;EPS=1e-7;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('../../work0600/stage/research/20261230-0600/absolute-contact-guard-final0600.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='a546bb31d57f38be3c4e8f77556e394b82c88638e2a2bc764cc631350704e1bd';q=np.load(qpath);X=p['rest'];F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];idx=q['index'];Z=B.copy();Z[:,idx]=q['position'];deltaProof=json.load(open('../../work0600/stage/research/20261230-0600/guard-final-delta0600.json'));assert deltaProof['candidateSHA']==hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();I=np.asarray(deltaProof['index'],int);cf=np.asarray(deltaProof['faceIds'],int);assert np.array_equal(cf,np.flatnonzero(np.isin(F,I).any(1)));rig=json.load(open('/tmp/rig1280530.json'));RR={round(r['elev']*128):r['bones']for r in rig['rows']}
# Exact fixed-plane cubic coefficient bound from original prior native guard.
txt=Path('anatomy/shoulder-pose-field-v076.js').read_text();data=json.JSONDecoder().raw_decode(txt[txt.index('const data=')+len('const data='):])[0];assert data['signature']==rig['signature'];E=np.array(data['elevationKnots'],float);P0=np.array(data['planeKnots'],float);assert P0[-1]==90
values=json.JSONDecoder().raw_decode(txt[txt.index('data.values=new Float32Array(')+len('data.values=new Float32Array('):])[0];V=np.array(values,dtype='f4').astype(float).reshape(len(E),len(P0),6)[:,-1,:];h=np.pi/180
def absmax(c,lo,hi):
 v=[abs(np.polynomial.polynomial.polyval(lo,c)),abs(np.polynomial.polynomial.polyval(hi,c))]
 if len(c)>1:v.extend(abs(np.polynomial.polynomial.polyval(float(z.real),c))for z in np.polynomial.polynomial.polyroots(np.arange(1,len(c))*c[1:])if abs(z.imag)<1e-12 and lo<z.real<hi)
 return max(v)
def coeff(i,j):
 a=V[max(i-1,0),j];b=V[i,j];c=V[i+1,j];d=V[min(i+2,len(E)-1),j];w=E[i+1]-E[i];m=0 if i==0 else (c-a)*w/(E[i+1]-E[i-1]);n=0 if i==len(E)-2 else (d-b)*w/(E[i+2]-E[i]);return np.array([b,m,3*(c-b)-2*m-n,2*(b-c)+m+n])
rates=[]
for a,b in zip(A[:-1],A[1:]):
 i=min(len(E)-2,int(np.searchsorted(E,(a+b)/2,side='right')-1));assert E[i]<=a and b<=E[i+1];w=E[i+1]-E[i];lo=(a-E[i])/w;hi=(b-E[i])/w;v=[];ac=[]
 for j in range(3):
  c=coeff(i,j);v.append(absmax(np.array([c[1],2*c[2],3*c[3]])*h/w,lo,hi));ac.append(absmax(np.array([2*c[2],6*c[3]])*h/(w*w),lo,hi))
 rates.append(sum(v)**2+sum(ac))
rad=N(X-np.array(RR[87*128]['clavicle']['rest'])/S);rad[C!=2]=0;maxrad=rad.max();facerad=rad[F].max(1)
# Endpoint and intermediate F32 rounding error, both can contribute one
# combined full ulp per coordinate. 1.2 factor plus numeric reserve.
maxcoord=np.max(np.abs(Z));rounding=float(np.spacing(np.float32(maxcoord*1.01)))*np.sqrt(3)/S*1.2+1e-6;assert rounding<.001
maxerr=max(rates)*maxrad*(1/32)**2/8+rounding
# Full union AABB enlarged by maximum per-face chord/rounding bound.
lo=np.full((len(F),3),np.inf);hi=-lo.copy()
for v in Z:
 t=v[F].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
lo-=maxerr;hi+=maxerr;cc=(lo+hi)/2;rr=N((hi-lo)/2);bins=np.frexp(rr)[1];ps=[]
for b in np.unique(bins):
 ids=np.flatnonzero(bins==b);tree=cKDTree(cc[ids]);upper=rr[ids].max()
 for k in range(0,len(cf),400):
  ii0=cf[k:k+400];ls=tree.query_ball_point(cc[ii0],rr[ii0]+upper+EPS);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(v,int)for v in ls])];ok=(ii!=jj)&((lo[ii]<=hi[jj]+EPS)&(lo[jj]<=hi[ii]+EPS)).all(1);ii,jj=ii[ok],jj[ok];ok=~(F[ii,:,None]==F[jj,None,:]).any((1,2));ps.append(np.sort(np.c_[ii[ok],jj[ok]],1))
pairs=np.unique(np.concatenate(ps),axis=0);print('enlarged broad',len(pairs),'maxerr',maxerr,'round',rounding,flush=True)
def axes(a,b):
 ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);x=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(x);return x/np.maximum(ln[:,:,None],1e-30),ln
def certify(v0,v1,P,speed,dt):
 T0=v0[F];T1=v1[F];a0=T0[P[:,0]];a1=T1[P[:,0]];b0=T0[P[:,1]];b1=T1[P[:,1]];err=rounding+facerad[P]*speed*dt*dt/8;pad=err.sum(1)+EPS
 al=np.minimum(a0.min(1),a1.min(1));ah=np.maximum(a0.max(1),a1.max(1));bl=np.minimum(b0.min(1),b1.min(1));bh=np.maximum(b0.max(1),b1.max(1));maybe=((al<=bh+pad[:,None])&(bl<=ah+pad[:,None])).all(1);sel=np.flatnonzero(maybe);un=[]
 for k in range(0,len(sel),2500):
  j=sel[k:k+2500];a=(a0[j]+a1[j])*.5;b=(b0[j]+b1[j])*.5;ax,ln=axes(a,b)
  # One fixed axis must separate each endpoint in same direction. All
  # differences of vertex projections are then positive throughout chord.
  def proj(a,b):
   o=a[:,0:1];pa=np.einsum('nvi,nki->nkv',a-o,ax);pb=np.einsum('nvi,nki->nkv',b-o,ax);return pa.min(2)-pb.max(2),pb.min(2)-pa.max(2)
  g0,h0=proj(a0[j],b0[j]);g1,h1=proj(a1[j],b1[j]);g=np.maximum(np.minimum(g0,g1),np.minimum(h0,h1));g[ln<1e-10]=-np.inf;ok=g.max(1)>pad[j];un.extend(j[~ok].tolist())
 return P[np.asarray(un,int)],len(sel)
def native(i,j):
 if j==0:return Z[i].astype(float)/S
 if j==4:return Z[i+1].astype(float)/S
 t=j/4;v=((1-t)*Z[i].astype(float)+t*Z[i+1].astype(float))/S;r=RR[round((A[i]+t/32)*128)]['clavicle'];v[C==1]=X[C==1];v[C==2]=Rotation.from_quat(r['q']).apply(X[C==2]-np.array(r['rest'])/S)+np.array(r['p'])/S;return (v*S).astype('<f4').astype(float)/S
rows=[]
for i in range(len(A)-1):
 a=Z[i].astype(float)/S;b=Z[i+1].astype(float)/S;un,n=certify(a,b,pairs,rates[i],1/32);rem=set();details=[]
 if len(un):
  for j in range(4):
   pp,m=certify(native(i,j),native(i,j+1),un,rates[i],1/128);rem.update(map(tuple,pp));details.append({'subinterval':j,'unresolved':len(pp)})
 row={'interval':[float(A[i]),float(A[i+1])],'AABBPossible':n,'unresolvedBeforeSubdivision':len(un),'unresolvedAfter':len(rem),'unresolvedPairs':sorted(rem),'subdivision':details};rows.append(row)
 if i%8==0 or rem:print(row,flush=True)
 out={'scope':__doc__,'sourceSHA':str(q['sourceSHA']),'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'fieldSignature':rig['signature'],'fieldSHA':H(txt.encode()),'maxClavicleAccelPerDeg2':max(rates),'maxPinRadiusMm':maxrad,'roundingEnvelopeMm':rounding,'wholeTrackInflationMm':maxerr,'unionPairs':len(pairs),'rows':rows,'releaseReady':False};Path('../../work0600/stage/research/20261230-0600/guard-final-nonadjacent-interval0530.json').write_text(json.dumps(out,indent=2,default=int))
print('summary',sum(r['unresolvedBeforeSubdivision']for r in rows),sum(r['unresolvedAfter']for r in rows),flush=True)
