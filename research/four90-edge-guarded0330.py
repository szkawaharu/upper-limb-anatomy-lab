"""Independent static mid/post edge-band correction with explicit anterior-deltoid separation, preserving source pins.
Exact F32 verification; no continuous or other muscle/bone certificate."""
from pathlib import Path
s=Path('research/four90-midpost-trial0330.py').read_text()
exec(compile(s[:s.index("def solve(")],'trial helper','exec'))
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix

# Reproduce the single introduced mid/anterior pair from actual source artifact.
from direct_sat_contact_v077 import candidate_axes,projection_gap
A=Path('/tmp/stock90-0330');assert H(Path('/tmp/stock90-0330.zip').read_bytes())=='47f1d430a5198b7ae301cf644fbdd33b22d4ff17ea025a938fe1b46e4a59ef80'
sr=json.loads((A/'receipt.json').read_text());sp=next(x for x in sr['poses'] if x['fullPose']['elev']==90);assert sp['bones']==cfg['rig']
ar=next(x for x in sp['rows'] if x['id']=='v60DeltAnt');bb=(A/ar['positions']['file']).read_bytes();fb=(A/ar['faces']['file']).read_bytes();assert H(bb)==ar['positions']['sha'] and H(fb)==ar['faces']['sha']
ant=np.frombuffer(bb,'<f4').reshape(-1,3).astype(float)/S;af=np.frombuffer(fb,'<u4').reshape(-1,3)
guardIds=F[17657];B=ant[af[4455]];A0=Y[guardIds]
axes=candidate_axes(A0,B);guardN=max(axes,key=lambda n:projection_gap(A0,B,n));oldGap=projection_gap(A0,B,guardN);assert oldGap>0.009
guardLimit=float((B@guardN).min()-.003)
print('guard prior positive separation',oldGap,'axis',guardN.tolist(),flush=True)
def improve(k):
 x,y,f,c=X0[k],P[k],faces[k],fixed[k];e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 l0=N(x[e[:,0]]-x[e[:,1]]);l=N(y[e[:,0]]-y[e[:,1]]);r=l/l0
 bad=np.flatnonzero((r<.5)|(r>2));assert len(bad)==[24,8][k]
 core=set(e[bad].ravel().tolist());assert not any(c[v] for v in core)
 active=set(core)
 for _ in range(3):active|=set(v for a in active for v in adj[k][a])
 ix=np.asarray(sorted(v for v in active if not c[v]),int);mapv=np.full(len(x),-1,int);mapv[ix]=np.arange(len(ix))
 ei=np.flatnonzero(np.isin(e,ix).any(1));fi=np.flatnonzero(np.isin(f,ix).any(1));ee=e[ei];ff=f[fi];L=l0[ei];A=N(np.cross(x[ff[:,1]]-x[ff[:,0]],x[ff[:,2]]-x[ff[:,0]]));dim=3*len(ix)
 # Small conservative reserve inside hard band. Area target remains 0.5–2
 # but reserve protects exact nonlinear/F32 readback.
 def data(d):
  p=y.copy();p[ix]+=d.reshape(-1,3);v=p[ee[:,1]]-p[ee[:,0]];u=N(v);erv=u/L
  aa,bb,cc=p[ff].transpose(1,0,2);p1=bb-aa;p2=cc-aa;cr=np.cross(p1,p2);a=N(cr);arv=a/A
  return p,v,u,erv,p1,p2,cr,a,arv
 def res(d):
  p,v,u,er,p1,p2,cr,a,ar=data(d)
  er1=np.minimum(er-.5015,0)+np.maximum(er-1.9985,0)
  ar1=np.minimum(ar-.5015,0)+np.maximum(ar-1.9985,0)
  extra=np.maximum((p[guardIds]@guardN)-guardLimit,0)*10 if k==0 else np.empty(0)
  return np.r_[er1,ar1,extra,d*.0005]
 def jac(d):
  p,v,u,er,p1,p2,cr,a,ar=data(d);z=v/np.maximum(u[:,None],1e-30)/L[:,None];z*=((er<.5015)|(er>1.9985))[:,None]
  aN=cr/np.maximum(a[:,None],1e-30);gb=np.cross(p2,aN)/A[:,None];gc=np.cross(aN,p1)/A[:,None];ga=-gb-gc
  ws=((ar<.5015)|(ar>1.9985))[:,None];g=[ga*ws,gb*ws,gc*ws]
  rows=[];cols=[];vals=[]
  def append(ids,gr,offset):
   for j in range(3):
    ok=mapv[ids]>=0;rows.extend((offset+np.flatnonzero(ok)).tolist());cols.extend((mapv[ids[ok]]*3+j).tolist());vals.extend(gr[ok,j].tolist())
  append(ee[:,0],-z,0);append(ee[:,1],z,0)
  for j in range(3):append(ff[:,j],g[j],len(ee))
  off=len(ee)+len(ff)
  if k==0:
   vv=(p[guardIds]@guardN)>guardLimit;append(guardIds,vv[:,None]*guardN[None]*10,off);off+=len(guardIds)
  rows.extend(range(off,off+dim));cols.extend(range(dim));vals.extend([.0005]*dim)
  return csr_matrix((vals,(rows,cols)),shape=(off+dim,dim))
 opt=least_squares(res,np.zeros(dim),jac=jac,bounds=(-.25,.25),max_nfev=160,ftol=1e-10,gtol=1e-10,xtol=1e-10)
 z=(data(opt.x)[0]*S).astype('<f4').astype(float)/S
 assert np.array_equal(z[c],y[c])
 zidx=np.flatnonzero((z!=y).any(1));info={'muscle':['mid','post'][k],'originalBadEdges':len(bad),'active':len(ix),'changed':len(zidx),'maxMoveMm':float(N(z-y).max()),'optSuccess':bool(opt.success),'cost':float(opt.cost),'nfev':int(opt.nfev),'metrics':metric(x,z,f)}
 return z,zidx,info
Z=[];ix=[];infos=[]
for k in range(2):
 z,i,r=improve(k);Z.append(z);ix.append(i);infos.append(r);print(json.dumps(r),flush=True)
q=pair(Z[0][F],Z[1][G]);r={'scope':__doc__,'baselineMetrics':baseline,'newMetrics':infos,'restIntersections':len(base[0]),'baseNew':len(witness),'candidateNew':len(q[0]-base[0]),'candidatePose':len(q[0]),'candidateNewRelativePose':len(q[0]-p0[0]),'candidateUncertain':len(q[1]),'releaseReady':False}
out=O/'edge-guarded-delta0330.npz';np.savez_compressed(out,midIndex=ix[0].astype('<u4'),midPosition=(Z[0][ix[0]]*S).astype('<f4'),postIndex=ix[1].astype('<u4'),postPosition=(Z[1][ix[1]]*S).astype('<f4'));r['anteriorWitness']={'pair':[17657,4455],'oldGap':oldGap,'guardedGap':projection_gap(Z[0][guardIds],B,guardN),'axis':guardN.tolist()};r['deltaSHA']=H(out.read_bytes());(O/'edge-guarded0330.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
