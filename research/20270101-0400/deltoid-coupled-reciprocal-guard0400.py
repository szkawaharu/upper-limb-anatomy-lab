"""Inject full local fixed-neighbor point and closed bone reciprocal depth
guards for BOTH exact closed shared deltoid movers. Never query an open
stock surface as signed target. Muscle point clearance is same-pose .005mm;
bone source reserve threshold .1mm. Keep actual owner and prior frozen
support fixed, no clinical/release claim."""
reciprocal=[]
def sample_points(A,B,F,lo,hi):
 ids=np.flatnonzero(((B[F].min(1)<=hi)&(B[F].max(1)>=lo)).all(1))
 if not len(ids):return np.empty((0,3)),np.empty((0,3))
 I=np.unique(F[ids]);E=np.unique(np.sort(F[ids][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 sp=lambda X:np.vstack([X[I],X[E].mean(1),X[F[ids]].mean(1)])
 x,y=sp(A),sp(B);sel=((y>=lo)&(y<=hi)).all(1);return x[sel],y[sel]
ns=json.load(open(G/'deltoid-humerus-neighbors0400.json'))['neighbors']
for k in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);Y0=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;j,w=weights(X,z['lo'],n,h);moved=((loc[j]>=0)&(w>1e-12)).any(1);affected=np.flatnonzero(moved[F].any(1))
 if not len(affected):continue
 pts=np.unique(F[affected]);pad=np.sqrt(3)*trust+3.;low=Y0[pts].min(0)-pad;high=Y0[pts].max(0)+pad
 X0=np.fromfile(P/f'{k}-source-original.bin','<f8').reshape(-1,3);X0=np.c_[-(X0[:,0]+14),1.7/S+X0[:,2]-1341,X0[:,1]+72+.08/S];F0=np.fromfile(P/f'{k}-source-faces.bin','<u4').reshape(-1,3)
 qv=[];res=[];thr=[];meta=[]
 with nd.Mesh(X0,F0)as meshSource:
  for bone,fn in bones.items():
   p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[p.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();o=reader.GetOutput();vs=vtk_to_numpy(o.GetPoints().GetData()).astype(float);A=np.c_[-(vs[:,0]+14),1.7/S+vs[:,2]-1341,vs[:,1]+72+.08/S];AF=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
   rb=rig.get(bone);B=Rotation.from_quat(rb['q']).apply(A-np.array(rb['rest'])/S)+np.array(rb['p'])/S if rb else A
   a,b=sample_points(A,B,AF,low,high)
   if not len(b):continue
   ds,_,_,fl,_=meshSource.query(a,threads=4);assert not ((fl!=0)&(abs(ds)>1e-6)).any();qv.append(b);res.append(np.maximum(-ds,0));thr.append(np.full(len(b),.1));meta.append(dict(kind='bone',id=bone,points=len(b)))
 for st in ns:
  l=st['muscle']
  if l in ['v60DeltMid','v60DeltPost']:continue
  f=st['files']
  def read2(key):r=f[key];b=Path(r['path']).read_bytes();assert H(b)==r['hash'];return np.frombuffer(b,r['dtype']).reshape(-1,3)
  A=read2('positions').astype(float)/S;AF=read2('faces');a,b=sample_points(A,A,AF,low,high)
  if not len(b):continue
  qv.append(b);res.append(np.zeros(len(b)));thr.append(np.full(len(b),.005));meta.append(dict(kind='muscle point query only',id=l,points=len(b)))
 Q=np.concatenate(qv);reserve=np.concatenate(res);threshold=np.concatenate(thr)
 with nd.Mesh(Y0,F)as M:d0,fi,bc,fl,_=M.query(Q,threads=4)
 assert not ((fl!=0)&(abs(d0)>1e-6)).any()
 flag=np.zeros(len(F),bool);flag[affected]=True;ri=np.flatnonzero(flag[fi]);rf=F[fi[ri]];rx=np.einsum('ij,ijk->ik',bc[ri],X[rf]);rj,rw=weights(rx,z['lo'],n,h);rC=np.einsum('ij,ijk->ik',bc[ri],Y0[rf]);vec=rC-Q[ri];dist=np.linalg.norm(vec,axis=1);assert np.max(abs(dist-abs(d0[ri])))<1e-8
 limit=np.minimum(d0,-reserve-.8*threshold);slack=d0-limit
 ax=-vec/np.maximum(dist[:,None],1e-30)*np.sign(d0[ri])[:,None];bad=dist<1e-10;sph=(d0[ri]<0)&~bad;rad=-limit[ri];assert np.all(rad[sph]>=dist[sph]-1e-8)
 start=len(rhs)
 for i in np.flatnonzero(~bad):cut(rj[i],rw[i],ax[i],slack[ri[i]])
 for i in np.flatnonzero(bad):
  for a in np.eye(3):cut(rj[i],rw[i],a,0);cut(rj[i],rw[i],-a,0)
 rec=dict(muscle=k,points=len(Q),affectedNearest=len(ri),insideBall=int(sph.sum()),initialCuts=len(rhs)-start,meshes=meta,baselineAdverse=int((np.maximum(-d0,0)-reserve>threshold).sum()));print('reciprocal',rec,flush=True)
 reciprocal.append(dict(k=k,X=X,F=F,Y0=Y0,j=j,w=w,moved=moved,Q=Q,reserve=reserve,threshold=threshold,d0=d0,ri=ri,rj=rj,rw=rw,vec=vec,sph=sph,rad=rad,meta=rec))
# The exact material map is shared, so new parent intersections are forbidden,
# but pre-existing overlap depth can still change. Protect both directions
# with relative target-witness MINUS moving-query displacement.
for k,l in [('v60DeltMid','v60DeltPost'),('v60DeltPost','v60DeltMid')]:
 X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);Y0=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;j,w=weights(X,z['lo'],n,h);moved=((loc[j]>=0)&(w>1e-12)).any(1);affected=np.flatnonzero(moved[F].any(1))
 Xq=np.fromfile(P/f'{l}-source-mm.bin','<f8').reshape(-1,3);Fq=np.fromfile(P/f'{l}-faces.bin','<u4').reshape(-1,3);Yq=np.fromfile(P/f'{l}-decoded.bin','<f8').reshape(-1,3)/S;jq,wq=weights(Xq,z['lo'],n,h);mq=((loc[jq]>=0)&(wq>1e-12)).any(1);aq=np.flatnonzero(mq[Fq].any(1))
 if not len(affected)and not len(aq):continue
 B=np.vstack([Y0[np.unique(F[affected])],Yq[np.unique(Fq[aq])]]);pad=np.sqrt(3)*trust+3.;low=np.maximum(B.min(0)-pad,Y0.min(0)-pad);high=np.minimum(B.max(0)+pad,Y0.max(0)+pad)
 SX,Q=sample_points(Xq,Yq,Fq,low,high)
 if not len(Q):continue
 qj,qw=weights(SX,z['lo'],n,h);qmove=((loc[qj]>=0)&(qw>1e-12)).any(1)
 with nd.Mesh(Y0,F)as M:d0,fi,bc,fl,_=M.query(Q,threads=4)
 assert not ((fl!=0)&(abs(d0)>1e-6)).any()
 reserve=np.zeros(len(Q));threshold=np.full(len(Q),.005);flag=np.zeros(len(F),bool);flag[affected]=True;ri=np.flatnonzero(flag[fi]|qmove);
 if not len(ri):continue
 rf=F[fi[ri]];rx=np.einsum('ij,ijk->ik',bc[ri],X[rf]);tj,tw=weights(rx,z['lo'],n,h);rj=np.c_[tj,qj[ri]];rw=np.c_[tw,-qw[ri]]
 rC=np.einsum('ij,ijk->ik',bc[ri],Y0[rf]);vec=rC-Q[ri];dist=np.linalg.norm(vec,axis=1);assert np.max(abs(dist-abs(d0[ri])))<1e-8
 limit=np.minimum(d0,-.004);slack=d0-limit;ax=-vec/np.maximum(dist[:,None],1e-30)*np.sign(d0[ri])[:,None];bad=dist<1e-10;sph=(d0[ri]<0)&~bad;rad=-limit[ri];assert np.all(rad[sph]>=dist[sph]-1e-8)
 start=len(rhs)
 for i in np.flatnonzero(~bad):cut(rj[i],rw[i],ax[i],slack[ri[i]])
 for i in np.flatnonzero(bad):
  for a in np.eye(3):cut(rj[i],rw[i],a,0);cut(rj[i],rw[i],-a,0)
 rec=dict(muscle=k,movingQuery=l,points=len(Q),affectedNearest=len(ri),insideBall=int(sph.sum()),initialCuts=len(rhs)-start,baselineAdverse=int((np.maximum(-d0,0)>threshold).sum()));print('coupled reciprocal',rec,flush=True)
 reciprocal.append(dict(k=k,query=l,X=X,F=F,Y0=Y0,j=j,w=w,moved=moved,Q=Q,qj=qj,qw=qw,qmove=qmove,reserve=reserve,threshold=threshold,d0=d0,ri=ri,rj=rj,rw=rw,vec=vec,sph=sph,rad=rad,meta=rec))
def ball_cuts(delta):
 ar=[];ac=[];av=[];ab=[];records=[];total=0;maxbad=0.
 for r in reciprocal:
  v=r['vec']+np.einsum('ij,ijk->ik',r['rw'],delta[r['rj']]);nn=np.linalg.norm(v,axis=1);ex=nn-r['rad'];sel=np.flatnonzero(r['sph']&(ex>1e-7));total+=len(sel);maxbad=max(maxbad,float(ex[r['sph']].max(initial=0)));records.append([r['k'],len(sel)])
  if not len(sel):continue
  axes=v[sel]/nn[sel,None];bound=r['rad'][sel]-np.einsum('ij,ij->i',axes,r['vec'][sel]);assert bound.min(initial=0)>-1e-8
  for i,k in enumerate(sel):
   jj=r['rj'][k];ww=r['rw'][k];mask=loc[jj]>=0;cc=(3*loc[jj][mask,None]+np.arange(3)).ravel();vv0=(ww[mask,None]*axes[i]).ravel();ok=abs(vv0)>1e-15
   if ok.any():ar.extend([len(ab)]*int(ok.sum()));ac.extend(cc[ok].tolist());av.extend(vv0[ok].tolist());ab.append(max(0,float(bound[i])))
 return coo_matrix((av,(ar,ac)),shape=(len(ab),nv)).tocsr(),np.asarray(ab),dict(total=total,maxMm=maxbad,byTarget=records)
def reciprocal_samples(U):
 checks=[];feedback=[]
 for r in reciprocal:
  Y1=r['Y0'].copy();m=r['moved'];Y1[m]+=np.einsum('ij,ijk->ik',r['w'][m],(U-Y)[r['j'][m]])
  Q1=r['Q'].copy();
  if 'qj'in r:Q1+=np.einsum('ij,ijk->ik',r['qw'],(U-Y)[r['qj']])
  with nd.Mesh(Y1,r['F'])as M:d1,f1,bc1,fl,_=M.query(Q1,threads=4)
  b=np.maximum(-r['d0'],0)-r['reserve'];c=np.maximum(-d1,0)-r['reserve'];bad=(c>np.maximum(b,r['threshold'])+1e-6)|((fl!=0)&(abs(d1)>1e-6));idx=np.flatnonzero(bad)
  witnesses=[]
  for i in idx[np.argsort(-(c-np.maximum(b,r['threshold']))[idx])][:40]:
   fi=int(f1[i]);ff=r['F'][fi];xx=bc1[i]@r['X'][ff];vec=Q1[i]-bc1[i]@Y1[ff];nr=np.linalg.norm(vec)
   witnesses.append(dict(sample=int(i),sourceMm=xx.tolist(),posedPointMm=Q1[i].tolist(),baselineExtraMm=float(b[i]),currentExtraMm=float(c[i])))
   if (not m[ff].any() and not ('qmove'in r and r['qmove'][i])) or nr<1e-10 or (fl[i]!=0 and abs(d1[i])>1e-6):continue
   jj,ww=weights(xx[None,:],z['lo'],n,h);ax=-vec/nr*np.sign(d1[i]);desired=min(r['d0'][i],-r['reserve'][i]-r['threshold'][i])
   nodes=jj[0];w0=ww[0]
   if 'qj'in r:nodes=np.r_[nodes,r['qj'][i]];w0=np.r_[w0,-r['qw'][i]]
   feedback.append(dict(nodes=nodes,weights=w0,axis=ax,bound=float(d1[i]-desired-1e-7)))
  checks.append(dict(muscle=r['k'],bone='moving '+r['query']+' reciprocal' if 'query'in r else 'fixed query reciprocal',points=len(b),adverseBase=int((b>r['threshold']).sum()),adverseNow=int((c>r['threshold']).sum()),worsened=int(bad.sum()),maxExtra=float(c.max(initial=0)),maxWorsening=float((c-np.maximum(b,r['threshold'])).max(initial=0)),uncertain=int(((fl!=0)&(abs(d1)>1e-6)).sum()),witnesses=witnesses))
 return checks,feedback
