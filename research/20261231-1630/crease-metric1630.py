"""Measure artificial folds only across shared edges of subdivisions
of the *same original material face*. Original atlas normal changes
between distinct source faces are excluded to preserve source texture.
Select the visible shoulder region using CPU attribution of the
independently captured 105-degree near2 same-body frame."""
from pathlib import Path
import numpy as np,hashlib,json
D=Path('../grid1400');G=Path('../grid1600');S=.00555;seed='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600'
P=D/(seed+'-part');r=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);par=np.fromfile(P/'middle-parents.bin','<u4');assert H(X.tobytes())==r['sourceMmSHA']and H(F.tobytes())==r['facesSHA']and H(par.tobytes())==r['parentSHA']
vp=Path('research/20261231-1630/visible-parent1630.u32');assert H(vp.read_bytes())=='e64986d72838eb48feb0970ca237358260d4a4241b221fa1cf3da6ef42b4f447';visibleParents=np.fromfile(vp,'<u4');assert len(visibleParents)==3941 and np.all(visibleParents[1:]>visibleParents[:-1])
p2=D/'middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-part';r2=json.load(open(p2/'receipt.json'));assert r['facesSHA']==r2['facesSHA'] and r['parentSHA']==r2['parentSHA']
E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ix=np.lexsort((E[:,1],E[:,0]));ee=E[ix];assert np.array_equal(ee[::2],ee[1::2]);pairs=ix.reshape(-1,2)//3;edge=ee[::2];keep=(par[pairs[:,0]]==par[pairs[:,1]])&np.isin(par[pairs[:,0]],visibleParents);pairs=pairs[keep];edge=edge[keep]
# Restrict to true changes of adjacent normals across triangles, not
# duplicate source edge subdivisions or boundary differences.
weight=np.linalg.norm(X[edge[:,1]]-X[edge[:,0]],axis=1);assert np.all(weight>0);weight*=1000/weight.sum()
fi,rev=np.unique(pairs.ravel(),return_inverse=True);pairIx=rev.reshape(-1,2);v,rev=np.unique(F[fi].ravel(),return_inverse=True);ff=rev.reshape(-1,3)
def loss(P,gradient=False):
 A=P[ff];u=A[:,1]-A[:,0];v=A[:,2]-A[:,0];N=np.cross(u,v);nn=np.linalg.norm(N,axis=1);assert np.all(nn>0);n=N/nn[:,None];i,j=pairIx.T;dot=np.einsum('ij,ij->i',n[i],n[j]);L=float(weight@(1-dot));ang=np.degrees(np.arccos(np.clip(dot,-1,1)));q={'loss':L,'p50Deg':float(np.median(ang)),'p95Deg':float(np.percentile(ang,95)),'maxDeg':float(ang.max()),'over15Deg':int((ang>15).sum()),'over30Deg':int((ang>30).sum())}
 if not gradient:return q
 gn=np.zeros_like(n);np.add.at(gn,i,-weight[:,None]*(n[j]-dot[:,None]*n[i])/nn[i,None]);np.add.at(gn,j,-weight[:,None]*(n[i]-dot[:,None]*n[j])/nn[j,None]);gu=np.cross(v,gn);gv=np.cross(gn,u);G=np.zeros_like(P);np.add.at(G,ff[:,0],-gu-gv);np.add.at(G,ff[:,1],gu);np.add.at(G,ff[:,2],gv);return q,G
if __name__=='__main__':
 rows=[]
 for label,p in [('source',X),('near2',np.fromfile(p2/'middle-decoded.bin','<f8').reshape(-1,3)/S),('bonefinal',np.fromfile(P/'middle-decoded.bin','<f8').reshape(-1,3)/S),('patchguard',np.fromfile(D/(seed+'-patchguard1630-part')/'middle-decoded.bin','<f8').reshape(-1,3)/S)]:
  row={'mode':label,**loss(p[v])};rows.append(row)
  print(row)
 rng=np.random.default_rng(1630);p=np.fromfile(P/'middle-decoded.bin','<f8').reshape(-1,3)[v]/S;direction=rng.standard_normal(p.shape);direction/=np.linalg.norm(direction);q,g=loss(p,True);eps=1e-6;fn=(loss(p+eps*direction)['loss']-loss(p-eps*direction)['loss'])/(2*eps);analytic=float((direction*g).sum());assert abs(fn-analytic)<1e-4*max(abs(fn),1),[fn,analytic]
 rec={'scope':__doc__,'visibleOriginalParents':len(visibleParents),'sameParentPairs':len(pairs),'supportVertices':len(v),'rows':rows,'gradientCheck':{'finite':fn,'analytic':analytic},'releaseReady':False}
 (G/'crease-metric1630.json').write_text(json.dumps(rec,indent=2));print(rec)
 np.savez_compressed(G/'crease-metric1630.npz',v=v,ff=ff,pairIx=pairIx,weight=weight)
