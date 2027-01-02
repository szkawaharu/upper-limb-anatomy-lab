"""Compare exact source-separated muscle pair identities and source 5mm
bins across independent rejected charts. Stock endpoint weights diagnose
model support only; they are NOT histological attachment proof or approval
to reassign any owner. No deformation or release."""
from pathlib import Path
import json,gzip,hashlib,os,numpy as np
R=Path('/tmp/stock-midpoint0030');P=Path('../grid1500/deltoid-raw');G=Path('../grid1800');D=Path(os.getenv('QA_LEDGER_DIR','research/20270102-1800/neighbor-ledgers'));H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135)
receipt=json.load(open(D/'contact-receipt2030.json'));records=receipt['rows'];assert receipt['externalNew']==4106 and receipt['internalNew']==0 and receipt['unresolved']==0
variants={'broad1100':Path('research/20270101-1100'),'joint1130':Path('research/20270101-1130'),'reciprocal1130':Path('research/20270101-1130'),'dynamic1130':Path('research/20270101-1130'),'ring1800':D}
def filepath(v,k,l):
 p=variants[v];suffix=f'{k}--{l}'
 if v=='broad1100':return p/('fresh-'+suffix+'-source-contact-ledger1100.json.gz')
 if v=='ring1800':return p/(suffix+'-ledger.json.gz')
 pref={'joint1130':'shared-contact-contour1130','reciprocal1130':'shared-contact-contour-recip1130','dynamic1130':'shared-contact-contour-dynamic1130'}[v]
 return p/(pref+'-'+suffix+'-source-ledger.json.gz')
def stock(k,field,typ):
 q=next(x for x in sr['source']if x['id']==k)['files'][field];b=(R/'reference'/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,typ)
def classify(w):
 a=np.all(w==0,axis=1);b=np.all(w==1,axis=1);return np.where(a,'all0',np.where(b,'all1',np.where(np.any((w>0)&(w<1),axis=1),'freeWeight','mixedEndpoints')))
out=[]
for q in records:
 k,l=q['A'],q['B']
 if not q['newSourceSeparatedParentPairs'] or l in ['v60DeltMid','v60DeltPost']:continue
 src=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;faces=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');wa=stock(k,'weights','<f4')[parent];b=stock(l,'rest','<f4').reshape(-1,3).astype(float)/S;bf=stock(l,'faces','<u4').reshape(-1,3);wb=stock(l,'weights','<f4');assert len(wb)==len(b)
 sets={};bins={};nbr={};rows=[]
 for v in variants:
  f=filepath(v,k,l)
  if not f.exists():continue
  raw=json.load(gzip.open(f));assert raw['A']==k and raw['B']==l
  ar=np.array([[i['parentA'],i['parentB']]for i in raw['witnesses']],int);assert len(ar)==len(set(map(tuple,ar))) and len(ar)>0
  assert ar[:,0].max()<len(faces) and ar[:,1].max()<len(bf)
  a0=src[faces[ar[:,0]]].mean(1);b0=b[bf[ar[:,1]]].mean(1)
  sa=classify(wa[faces[ar[:,0]]]);sb=classify(wb[bf[ar[:,1]]])
  sets[v]=set(map(tuple,ar));bins[v]=set(map(tuple,np.floor(b0/5).astype(int)));nbr[v]=set(ar[:,1].tolist())
  rows.append(dict(variant=v,pairs=len(ar),uniqueNeighborParents=len(nbr[v]),unique5mmNeighborBins=len(bins[v]),movingSupport={c:int((sa==c).sum())for c in ['all0','all1','freeWeight','mixedEndpoints']},neighborStockSupport={c:int((sb==c).sum())for c in ['all0','all1','freeWeight','mixedEndpoints']},bothHaveFreeStockWeightPoints=int(((sa=='freeWeight')&(sb=='freeWeight')).sum()),neighborSourceBBoxMm=[b0.min(0).tolist(),b0.max(0).tolist()]))
 assert len(rows)==5
 common=set.intersection(*sets.values());commonB=set.intersection(*bins.values());commonN=set.intersection(*nbr.values())
 out.append(dict(muscle=k,neighbor=l,rows=rows,commonExactParentPairsAll5=len(common),commonNeighborParentsAll5=len(commonN),commonNeighborBins5mmAll5=len(commonB),ringBinsPresentInAnyPrior=len(bins['ring1800']&set.union(*(v for n,v in bins.items()if n!='ring1800'))),ringBinsPresentInAllPrior=len(bins['ring1800']&set.intersection(*(v for n,v in bins.items()if n!='ring1800')))))
report=dict(scope=__doc__,rows=out,releaseReady=False);(G/'neighbor-support-audit1800.json').write_text(json.dumps(report,indent=2)+'\n')
for q in out:print(q['muscle'],q['neighbor'],q['rows'][-1]['pairs'],q['rows'][-1]['neighborStockSupport'],q['rows'][-1]['bothHaveFreeStockWeightPoints'],'common bins',q['commonNeighborBins5mmAll5'],'ring bins',q['rows'][-1]['unique5mmNeighborBins'],'exact common',q['commonExactParentPairsAll5'])
