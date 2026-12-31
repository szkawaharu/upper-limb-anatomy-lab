"""Injected into the upper field solver after material/contact/depth setup.
Constrain fixed middle points against a moving upper triangle witness.
For an inside point, preserving a specific material witness within the
old distance ball is sufficient to bound positive penetration, even if the
nearest triangle changes. Iteratively add norm support planes; check full
native signed distances afterward for both inside/outside points. No
threshold relaxation, no source owner release, numeric research only."""
from pathlib import Path
recPath=Path(os.environ.get('QA_RECIPROCAL','../grid0130/reciprocal-middle-samples-pad5.npz'))
recMeta=json.load(open(recPath.with_suffix('.json')));rec=np.load(recPath);recQ=rec['Q'];recX=rec['X'];recD=rec['d0'];recR=rec['reserve'];recFi=rec['face'];recBc=rec['bary'];recFlag=rec['flag'];recSourceFlag=rec['sourceFlag'];recPrior=rec['rejectedDepth'];assert H(recQ.tobytes())==recMeta['posedSampleSHA']and H(recX.tobytes())==recMeta['sourceSampleSHA'];assert q['decodedSHA']==recMeta['upperBaseSHA'] and q['facesSHA']==recMeta['upperFaceSHA']
recBase=np.maximum(-recD,0)-recR;recLimit=np.minimum(recD,-recR-.004);recBound=recD-recLimit
aflag=np.zeros(len(F),bool);aflag[affected]=True;ri=np.flatnonzero(aflag[recFi]);rF=F[recFi[ri]]
# The old closest point is barycentrically embedded in one conforming source
# triangle. Its source-space coordinates belong to the same closed H3 tet.
rX=np.einsum('ij,ijk->ik',recBc[ri],X[rF]);rj,rw=weights(np.clip(rX,z['lo'],hi),z['lo'],n,h)
rC=np.einsum('ij,ijk->ik',recBc[ri],Y0[rF]);rVec=rC-recQ[ri];rDist=np.linalg.norm(rVec,axis=1);assert np.max(np.abs(rDist-np.abs(recD[ri])))<1e-8
rY=np.einsum('ij,ijk->ik',rw,Y[rj]);assert np.max(np.abs(rY-rC))<2e-8
# Derivative of a signed distance with respect to moving upper witness
# is the negative of its point-gradient (fixed middle point). Inside
# points are constrained by norm balls with outward normal C-Q.
rAxis=-rVec/np.maximum(rDist[:,None],1e-30)*np.sign(recD[ri])[:,None]
# d_new >= limit -> rAxis dot witness displacement <= d0-limit
rSlack=recBound[ri]
bad=(recFlag[ri]!=0)&(np.abs(recD[ri])>1e-6)|(recSourceFlag[ri]!=0)&(np.abs(recR[ri])>1e-6)|(rDist<1e-10)
sph=(recD[ri]<0)&(~bad)
ballRadius=-recLimit[ri];assert np.all(ballRadius[sph]>=rDist[sph]-1e-8)
# For near-zero or ambiguous signed witnesses, pin only the interpolated
# witness point (not the underlying source-owner group) in the local LP.
recStats=dict(points=len(recQ),affectedNearest=len(ri),insideBallWitnesses=int(sph.sum()),outsideWitnesses=int((~sph&~bad).sum()),ambiguous=int(bad.sum()),baselineNonzeroAdverse=int((recBase>.005).sum()),previousRejectedWorse=int((np.maximum(-recPrior,0)-recR>np.maximum(recBase,.005)+1e-6).sum()))
start=len(rhs)
for i in np.flatnonzero(~bad):cut(rj[i],rw[i],rAxis[i],rSlack[i])
for i in np.flatnonzero(bad):
 for e in np.eye(3):cut(rj[i],rw[i],e,0);cut(rj[i],rw[i],-e,0)
recStats['initialCuts']=len(rhs)-start
# Independent direction check of the rejected candidate in the linear
# reciprocal constraints and the stronger fixed-material witness balls.
oldRejected=np.load(G/'upper-contact-h3-sequential0100.npz')['field'];dr=np.einsum('ij,ijk->ik',rw,(oldRejected-Y)[rj]);ln=np.einsum('ij,ij->i',dr,rAxis)-rSlack
sv=np.linalg.norm(rVec+dr,axis=1)-ballRadius
recStats.update(previousRejectedLinearViolations=int(((ln>1e-7)&~bad).sum()),previousRejectedBallViolations=int(((sv>1e-7)&sph).sum()),previousRejectedMaxBallMm=float(sv[sph].max(initial=0)))
# Forward interior witness balls: moving upper sample vs fixed middle.
# Keep the old closest material point on the stationary middle surface.
fsel=np.flatnonzero((d0<0)&(fl==0)&(fls==0))
fv=Yc[sel[fsel]]-np.einsum('ij,ijk->ik',bc[fsel],V[Fb[f[fsel]]]);fdist=np.linalg.norm(fv,axis=1);assert np.max(abs(fdist+ d0[fsel]))<1e-8
fradius=-np.minimum(d0[fsel],-np.maximum(-ds[fsel],0)-.001)
assert np.all(fradius>=fdist-1e-8)
fj=jc[sel[fsel]];fw=wc[sel[fsel]]
recStats['forwardInsideBallWitnesses']=len(fsel)
# Existing depthCuts already enforced the forward tangent bound; subsequent
# sphere planes are appended to both direction sets in the same LP.
rj=np.vstack([rj,fj]);rw=np.vstack([rw,fw]);rVec=np.vstack([rVec,fv]);ballRadius=np.r_[ballRadius,fradius];sph=np.r_[sph,np.ones(len(fsel),bool)]
print('RECIPROCAL AND FORWARD initial',recStats,flush=True)
def rBallViolation(d):
 dr=np.einsum('ij,ijk->ik',rw,d[rj]);v=rVec+dr
 norm=np.linalg.norm(v,axis=1)
 return v,norm,norm-ballRadius
def rSupportMatrix(v,norm,sel):
 ax=v[sel]/norm[sel,None];bound=ballRadius[sel]-np.einsum('ij,ij->i',ax,rVec[sel]);assert bound.min(initial=0)>-1e-9
 iloc=loc[rj[sel]];ok=iloc>=0;C=(3*iloc[:,:,None]+np.arange(3)).reshape(-1,12);co=(rw[sel,:,None]*ax[:,None,:]).reshape(-1,12);ok=np.repeat(ok,3,axis=1)&(np.abs(co)>1e-15);rr=np.broadcast_to(np.arange(len(sel))[:,None],ok.shape)
 M=coo_matrix((co[ok],(rr[ok],C[ok])),shape=(len(sel),nv)).tocsr()
 return M,np.maximum(bound,0)
def reciprocalSamples(U):
 # Re-evaluate full queried patch against changed closed upper surface,
 # retaining *actual* decoded coordinates outside the modified region.
 V1=Y0.copy();V1[moved]+=np.einsum('ij,ijk->ik',w[moved],(U-Y)[j[moved]])
 with nd.Mesh(V1,F)as M:d1,f1,bc1,fl1,_=M.query(recQ,threads=4)
 now=np.maximum(-d1,0)-recR;bad=(now>np.maximum(recBase,.005)+1e-6)|((fl1!=0)&(np.abs(d1)>1e-6));idx=np.flatnonzero(bad)
 delta=now-np.maximum(recBase,.005);order=idx[np.argsort(-delta[idx])]
 checks=dict(muscle='v59TrapMiddle',bone='upperMovingReciprocal',points=len(recQ),adverseBase=int((recBase>.005).sum()),adverseNow=int((now>.005).sum()),worsened=len(idx),maxExtra=float(now.max(initial=0)),maxWorsening=float(delta.max(initial=0)),improved=int((now<recBase-1e-6).sum()),uncertain=int(((fl1!=0)&(np.abs(d1)>1e-6)).sum()),witnesses=[])
 fb=[]
 for v in order[:40]:
  fi=int(f1[v]);verts=F[fi];pp=bc1[v]@V1[verts];vec=recQ[v]-pp;nr=np.linalg.norm(vec)
  x=bc1[v]@X[verts]
  checks['witnesses'].append(dict(sampleIndex=int(v),sourceMm=recX[v].tolist(),upperSourceClosestMm=x.tolist(),face=fi,baselineExtra=float(recBase[v]),currentExtra=float(now[v])))
  if not aflag[fi] or nr<1e-10 or (fl1[v]!=0 and abs(d1[v])>1e-6):continue
  jj,ww=weights(np.clip(x[None,:],z['lo'],hi),z['lo'],n,h)
  ax=-vec/nr*np.sign(d1[v]);desired=recLimit[v]
  # Existing feedback uses -axis in its constraint; axis is derivative
  # of signed distance wrt witness displacement, not point displacement.
  fb.append(dict(nodes=jj[0],weights=ww[0],axis=ax,bound=float(d1[v]-desired-1e-7)))
 return checks,fb
