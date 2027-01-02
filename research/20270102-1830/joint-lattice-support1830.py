"""Source-conforming child support audit for all exact current
deltoid/serratus joint parent pairs. Characterize actual H6/H12 free lattice
weights separately from raw owner labels. No displacement, attachment
reassignment or contact acceptance."""
from pathlib import Path
import json,gzip,numpy as np,hashlib
G=Path('../grid1830');D=Path('../grid1400');S=.00555
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
ledger=json.load(gzip.open(G/'encoded-census/fresh-exact-base1830-ledger.json.gz'));part=D/'shared-midpost-canonical-partition-h6-p000';stem='shared-midpost-canonical-partition2100';c=np.load(part/(stem+'.npz'));r=json.load(open(part/(stem+'.json')));H=lambda b:hashlib.sha256(b).hexdigest();assert H(c['faces'].tobytes())==r['facesSHA']and H(c['parent'].tobytes())==r['parentsSHA']
z=np.load(G/'deltoid-fresh1351830.npz');Z=np.load(G/'serratus-fresh1351830-h12.npz');fixed=np.union1d(z['pinScapula'],z['pinHumerus']);assert len(fixed)==65 and len(Z['staticNodes'])==700
ranges=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges'];parts={}
for rg in ranges:
 k=rg['id'];sel=(c['parent']>=rg['faceStart'])&(c['parent']<rg['faceEnd']);pa=(c['parent'][sel]-rg['faceStart']).astype(int);F=c['faces'][sel];X=c['source'].astype(float)/S;parts[k]=(X,F,pa,z,fixed)
C=G/'serratus-cut';X=np.fromfile(C/'fresh-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(C/'cut-parents.bin','<u4');parts['v58Serratus']=(X,F,pa,Z,Z['staticNodes'])
def support(k,parents):
 X,F,pa,z,fixed=parts[k];p0=np.unique(parents);order=np.argsort(pa,kind='stable');pa0=pa[order];groups=[order[np.searchsorted(pa0,p,'left'):np.searchsorted(pa0,p,'right')]for p in p0];assert all(len(g)>0 for g in groups)
 ix=np.unique(F[np.concatenate(groups)]);j,w=weights(X[ix],z['lo'],z['n'],float(z['step']));f=(w*(~np.isin(j,fixed))).sum(1);by={}
 for p,g in zip(p0,groups):
  v=f[np.searchsorted(ix,np.unique(F[g]))];by[int(p)]=(float(v.min()),float(v.max()),float(v.mean()),int(len(v)),int((v>1e-12).sum()))
 return np.asarray([by[int(p)]for p in parents],float)
rows=[]
for q in ledger:
 if q['B']!='v58Serratus' or q['A']=='v58Serratus' or q['count']==0:continue
 pairs=np.array(q['sourceParentPairs'],int);a=support(q['A'],pairs[:,0]);b=support(q['B'],pairs[:,1]);rows.append(dict(pair=q['A']+'--'+q['B'],parentPairs=len(a),bothAnyFree=int(((a[:,1]>1e-12)&(b[:,1]>1e-12)).sum()),bothAllChildVerticesFree=int(((a[:,0]>1e-12)&(b[:,0]>1e-12)).sum()),serratusNoFree=int((b[:,1]<=1e-12).sum()),serratusAllChildVerticesFree=int((b[:,0]>1e-12).sum()),serratusMeanFreeWeightQuantiles=np.quantile(b[:,2],[0,.25,.5,.75,1]).tolist(),deltoidMeanFreeWeightQuantiles=np.quantile(a[:,2],[0,.25,.5,.75,1]).tolist()))
report=dict(scope=__doc__,rows=rows,releaseReady=False);(G/'joint-lattice-support1830.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
