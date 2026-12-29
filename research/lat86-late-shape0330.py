"""Numerical analytic chord enclosure for all changed lat faces/edges and
whole-sheet global signed volume, 86–86.75°; other support exactly unchanged.
Uses existing calibrated rig derivative bounds. Not directed-rounding or
local material/medical/whole-body proof."""
from pathlib import Path
src=Path('research/lat86-replay0330.py').read_text();exec(compile(src,'exact replay','exec'))
bounds=proof('0230','analytic-rest86-reserve-0230.json')['derivativeBounds'];Rs=bounds['Rscap'];Rh=bounds['Rhum'];Ps=bounds['pScapMm'];Ph=bounds['pHumMm']
w=W[:k];ea=A[:k];eb=B1[:k];j0=J0[:k];j1=J1[:k];cc=C[:k]
def sec(w):return abs(w[:,0])*Ps+N(w[:,1:4])*Rs+abs(w[:,4])*Ph+N(w[:,5:8])*Rh
def deriv(w,e1,e2,j0,j1,c):return sec(w)+6*N(e1)+2*N(e2)+2.14*N(j0)+4.27*N(j1)+(2/.75**2)*N(c)
def ed(a,i,j):return a[j]-a[i]
def echord(i,j,h2,rounding):
 return deriv(ed(w,i,j),ed(ea,i,j),ed(eb,i,j),ed(j0,i,j),ed(j1,i,j),ed(cc,i,j))*h2+N(rounding[i]+rounding[j])
def chord(a,b):
 u=b-a;l=np.sum(u*u,axis=1);t=np.clip(-np.sum(a*u,axis=1)/np.maximum(l,1e-300),0,1);return N(a+t[:,None]*u),np.maximum(N(a),N(b))
base=f32(X[:k]);changedF=F[np.isin(F,ix).any(1)];E=np.unique(np.sort(changedF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);E=E[np.isin(E,ix).any(1)]
LE=N(base[E[:,1]]-base[E[:,0]]);AR=N(np.cross(base[changedF[:,1]]-base[changedF[:,0]],base[changedF[:,2]]-base[changedF[:,0]]))
cent=base.mean(0);u0=base[F]-cent
def det(p,e,f):return float(np.einsum('ij,ij->i',p,np.cross(e,f)).sum()/6)
signed=det(u0[:,0],u0[:,1]-u0[:,0],u0[:,2]-u0[:,0])
assert signed!=0
rows=[];a0=86.75;prev=corrected(a0)[:k]
for a in [86.75-i/32 for i in range(1,25)]:
 cur=corrected(a)[:k];dt=a0-a;h2=dt*dt/8;vch=deriv(w,ea,eb,j0,j1,cc)*h2
 mag=(np.maximum(abs(prev),abs(cur))+vch[:,None])*S;upper=np.nextafter(mag.astype('<f4'),np.float32(np.inf));rounding=.5*np.spacing(upper).astype(float)/S+1e-8
 e0=ed(prev,E[:,0],E[:,1]);e1=ed(cur,E[:,0],E[:,1]);lo,hi=chord(e0,e1);err=echord(E[:,0],E[:,1],h2,rounding);loE=(lo-err)/LE;hiE=(hi+err)/LE
 f=changedF;e0=ed(prev,f[:,0],f[:,1]);e1=ed(cur,f[:,0],f[:,1]);f0=ed(prev,f[:,0],f[:,2]);f1=ed(cur,f[:,0],f[:,2]);c0=np.cross(e0,f0);c1=np.cross(e1,f1);loA,hiA=chord(c0,c1)
 de=echord(f[:,0],f[:,1],h2,rounding);df=echord(f[:,0],f[:,2],h2,rounding);err=.25*N(np.cross(e1-e0,f1-f0))+de*np.maximum(N(f0),N(f1))+df*np.maximum(N(e0),N(e1))+de*df
 loA=(loA-err)/AR;hiA=(hiA+err)/AR
 # Entire sheet0 volume, unchanged other sheets retain existing proof.
 t0=prev[F]-cent;t1=cur[F]-cent;p0=t0[:,0];p1=t1[:,0];e0=t0[:,1]-p0;e1=t1[:,1]-p1;f0=t0[:,2]-p0;f1=t1[:,2]-p1
 bern=np.array([det(p0,e0,f0),(det(p1,e0,f0)+det(p0,e1,f0)+det(p0,e0,f1))/3,(det(p0,e1,f1)+det(p1,e0,f1)+det(p1,e1,f0))/3,det(p1,e1,f1)])/signed
 dv=vch[F[:,0]]+N(rounding[F[:,0]]);de=echord(F[:,0],F[:,1],h2,rounding);df=echord(F[:,0],F[:,2],h2,rounding)
 ne=np.maximum(N(e0),N(e1));nf=np.maximum(N(f0),N(f1));np0=np.maximum(N(p0),N(p1))
 grad0=np.zeros_like(prev);grad1=np.zeros_like(prev);gradm=np.zeros_like(prev)
 for v in range(3):
  i,j=(v+1)%3,(v+2)%3
  np.add.at(grad0,F[:,v],np.cross(t0[:,i],t0[:,j])/6);np.add.at(grad1,F[:,v],np.cross(t1[:,i],t1[:,j])/6);np.add.at(gradm,F[:,v],(np.cross(t0[:,i],t1[:,j])+np.cross(t1[:,i],t0[:,j]))/12)
 gmax=np.maximum(np.maximum(abs(grad0),abs(grad1)),abs(gradm));linear=float((N(gmax)*vch+(gmax*rounding).sum(1)).sum());higher=float((dv*de*nf+dv*ne*df+np0*de*df+dv*de*df).sum()/6)
 error=(linear+higher)/abs(signed)*1.0001+1e-9;lv=float(bern.min()-error);hv=float(bern.max()+error)
 row={'angles':[a,a0],'edgeLower':float(loE.min()),'edgeUpper':float(hiE.max()),'areaLower':float(loA.min()),'areaUpper':float(hiA.max()),'unresolvedEdges':int(((loE<.5)|(hiE>2)).sum()),'unresolvedAreas':int(((loA<.5)|(hiA>2)).sum()),'volumeLower':lv,'volumeUpper':hv,'volumeUnresolved':not(.95<=lv<=hv<=1.05)}
 rows.append(row);print(json.dumps(row),flush=True);prev=cur;a0=a
r={'scope':__doc__,'deltaSHA':result['deltaSHA'],'affectedEdges':len(E),'affectedFaces':len(changedF),'intervals':len(rows),'unresolvedEdges':sum(x['unresolvedEdges']for x in rows),'unresolvedAreas':sum(x['unresolvedAreas']for x in rows),'unresolvedVolumes':sum(x['volumeUnresolved']for x in rows),'minVolume':min(x['volumeLower']for x in rows),'maxVolume':max(x['volumeUpper']for x in rows),'rows':rows,'releaseReady':False}
(out/'late-shape0330.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='rows'},flush=True)
