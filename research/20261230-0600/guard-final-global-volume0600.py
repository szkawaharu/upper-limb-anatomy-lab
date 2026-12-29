"""Global oriented closed-surface volume of absolute time2 candidate, 96
intervals, numerical cubic Bernstein hull plus conservative area-weighted
pin/F32 displacement bound. Not local material/tetrahedral preservation."""
import numpy as np,json,hashlib
from pathlib import Path
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
D=Path('../../work0600/stage/research/20261230-0600');p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');c=D/'absolute-contact-guard-final0600.npz';sha=hashlib.file_digest(open(c,'rb'),'sha256').hexdigest();assert sha==json.load(open(D/'guard-final-edge0600.json'))['candidateSHA']
z=np.load(c);A=z['angles'];X=p['rest'];F=p['sourceFaces'];C=p['classes'];B=p['nodesWorldFloat32'];B[:,z['index']]=z['position'];ref=json.load(open('../stage/research/20261230-0530/ramp-nonadjacent-interval0530.json'));curv=ref['wholeTrackInflationMm']-ref['roundingEnvelopeMm'];cnt=X.mean(0)
# Oriented closed topology: each undirected edge occurs twice oppositely.
ed=F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2);u,inv,counts=np.unique(np.sort(ed,1),axis=0,return_inverse=True,return_counts=True);assert (counts==2).all();assert not np.bincount(inv,weights=np.where(ed[:,0]<ed[:,1],1.,-1.)).any()
def det(a,b,c):return np.einsum('ij,ij->i',a,np.cross(b,c))
x=X[F]-cnt;V0=det(x[:,0],x[:,1],x[:,2]).sum()/6;assert V0>0
rows=[]
for i in range(len(A)-1):
 q0=B[i].astype(float)/S;q1=B[i+1].astype(float)/S;a=(q0[F]-cnt).transpose(1,0,2);b=(q1[F]-cnt).transpose(1,0,2)
 v0=det(*a).sum()/6;v3=det(*b).sum()/6
 v1=(det(b[0],a[1],a[2])+det(a[0],b[1],a[2])+det(a[0],a[1],b[2])).sum()/18
 v2=(det(a[0],b[1],b[2])+det(b[0],a[1],b[2])+det(b[0],b[1],a[2])).sum()/18
 coeff=np.array([v0,v1,v2,v3])
 ulp=np.spacing(np.maximum(np.abs(B[i]),np.abs(B[i+1]))).astype(float)/S
 eps=N(ulp*.5);eps[C==1]=0;eps[C==2]=N(ulp[C==2])+curv;eps+=1e-9;err=eps[F]
 aa=a[1]-a[0];ab=a[2]-a[0];ba=b[1]-b[0];bb=b[2]-b[0];k0=np.cross(aa,ab);k1=(np.cross(aa,bb)+np.cross(ba,ab))*.5;k2=np.cross(ba,bb)
 upper=np.maximum(np.maximum(N(k0),N(k1)),N(k2));e1=err[:,0]+err[:,1];e2=err[:,0]+err[:,2];diff=e1*np.maximum(N(ab),N(bb))+e2*np.maximum(N(aa),N(ba))+e1*e2
 # Along any straight interpolation from ideal chord to actual rounded mesh,
 # face normal area is bounded by upper+diff. Closed oriented-volume rate
 # equals surface flux of the piecewise-affine displacement field.
 volumePad=((upper+diff)*.5*err.mean(1)).sum()+1e-6
 lo=(coeff.min()-volumePad)/V0;hi=(coeff.max()+volumePad)/V0
 rows.append({'start':float(A[i]),'end':float(A[i+1]),'chordBernsteinVolumeMm3':coeff.tolist(),'volumePadMm3':float(volumePad),'minRatio':float(lo),'maxRatio':float(hi),'pass':bool(lo>=.95 and hi<=1.05)})
o={'scope':__doc__,'candidateSHA':sha,'closedOrientedEdges':len(u),'restVolumeMm3':float(V0),'rows':rows,'summary':{'intervals':len(rows),'failed':sum(not r['pass']for r in rows),'minRatio':min(r['minRatio']for r in rows),'maxRatio':max(r['maxRatio']for r in rows),'maxVolumePadMm3':max(r['volumePadMm3']for r in rows)},'releaseReady':False}
(D/'guard-final-global-volume0600.json').write_text(json.dumps(o,indent=2));print(o['summary'],flush=True)
