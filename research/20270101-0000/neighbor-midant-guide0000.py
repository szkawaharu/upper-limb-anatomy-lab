"""Try shallow newly encountered mid/anterior contacts at measured 134.5.
All exact child witnesses of selected parent pairs are used for soft
separation directions; hard source-owner/material and no-new-contact
verification remain mandatory."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,sys
D=Path('../grid1400');G=Path('../grid0000');S=.00555;base='direct-neighbor-postant-guard0000';P=D/(base+'-parts');R=Path('/tmp/stock-neighbor0000');H=lambda b:hashlib.sha256(b).hexdigest()
d=json.load(gzip.open(G/'neighbor-midant-diagnosis0000.json.gz'));old={tuple(q['parentPair'])for q in d['rows135']};new=[q for q in d['rows134p5']if tuple(q['parentPair'])not in old and -q['axisGapMm']<.01];target={tuple(q['parentPair'])for q in new}
r=next(q for q in json.load(open(P/'receipt.json'))['rows']if q['id']=='v60DeltMid');sr=json.load(open(R/'receipt.json'));pose=next(q for q in sr['poses']if q['angle']==134.5);st=next(q for q in sr['source']if q['id']=='v60DeltAnt')
def rd(p,t,k,dim=3):b=p.read_bytes();assert H(b)==k;return np.frombuffer(b,t).reshape(-1,dim)
X=rd(P/'v60DeltMid-source-mm.bin','<f8',r['sourceMmSHA']);V=rd(P/'v60DeltMid-decoded.bin','<f8',r['decodedSHA'])/S;F=rd(P/'v60DeltMid-faces.bin','<u4',r['facesSHA']);pa=rd(P/'v60DeltMid-parents.bin','<u4',r['parentSHA'],1).ravel();A=rd(R/pose['files']['v60DeltAnt']['name'],'<f4',pose['files']['v60DeltAnt']['sha']).astype(float)/S;AF=rd(R/'reference'/st['files']['faces']['name'],'<u4',st['files']['faces']['sha'])
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
acc={};e=[];p=np.fromfile(P/'v60DeltMid--v60DeltAnt-pairs.u32','<u4').reshape(-1,2);q=json.load(gzip.open(P/'v60DeltMid--v60DeltAnt-ledger.json.gz'));assert len(p)==q['broad']['exactCandidates']
for i,j in p:
 if (int(pa[i]),int(j))not in target:continue
 gap,ax=sat(V[F[i]],A[AF[j]])
 if gap>1e-9:continue
 if gap<-.05:continue
 e.append(dict(child=[int(i),int(j)],parent=[int(pa[i]),int(j)],gapMm=gap,axis=ax.tolist()))
 for k in F[i]:acc[int(k)]=acc.get(int(k),np.zeros(3))-ax*(max(-gap,0)+.006)
rows=[dict(muscle='v60DeltMid',source=X[k].tolist(),current=V[k].tolist(),safeDelta=(v/np.linalg.norm(v)*min(.025,np.linalg.norm(v))).tolist(),safeAlpha=1.,visibilityWeight=float(np.linalg.norm(v)),sourceVertex=k)for k,v in acc.items()if np.linalg.norm(v)>1e-10]
out=dict(scope=__doc__,kind='crease',candidate=base,rows=rows,targets=[list(x)for x in sorted(target)],childWitnesses=e,releaseReady=False);(G/'neighbor-midant-guide0000.json').write_text(json.dumps(out,indent=2));print('parent targets',len(target),'child pairs',len(e),'directions',len(rows))
