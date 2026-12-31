"""Audit original implementation's hard weight zero using source path
heuristic (v60Weight and v601 lock). No new attachment candidates."""
from pathlib import Path
import numpy as np,json,hashlib,re
D=Path('../grid2100');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');S=.00555
r=json.load(open(R/'receipt.json'));st=next(x for x in r['source']if x['id']=='v60DeltAnt');W=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');X=np.fromfile(P/'v60DeltAnt-coarse64.bin','<f8').reshape(-1,3)/S;parent=np.fromfile(P/'v60DeltAnt-parent.bin','<u4')
html=Path('index.html').read_text();A=json.loads(re.search(r'origin.v60DeltAnt=src\((\[.*?\])\);',html).group(1));B=json.loads(re.search(r'insertion.v60DeltAnt=src\((\[.*?\])\);',html).group(1));mm=lambda v:np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S]
A=mm(np.array(A));B=mm(np.array(B));f=lambda a:np.linalg.norm(X-(a[0]+np.clip((X-a[0])@(a[1]-a[0])/np.sum((a[1]-a[0])**2),0,1)[:,None]*(a[1]-a[0])),axis=1)
a=f(A);b=f(B);origin=(a<8)&(a<b*.7);insert=(b<8)&(b<a*.7);ratio=a/np.maximum(a+b,1e-9);pred=origin|(~insert&(ratio<=.1));print('zero matches',np.array_equal(pred,W==0),'pred',pred.sum(),'observed',int((W==0).sum()));bad=np.zeros(len(parent),bool)
for q in json.load(open('../grid2030/shared-midpost-owner-depth2030.json'))['witnesses']:
 if q['muscle']=='v60DeltAnt'and q['group']=='raw':bad[q['id']]=True
rows=[]
for label,p in [('all coarse',np.arange(len(W))),('fixed coarse',np.flatnonzero(W==0)),('adverse raw inherited',parent[bad])]:
 rows.append(dict(group=label,count=len(p),explicitWithin8=int(origin[p].sum()),ratioCutoffOnly=int((~origin[p]&pred[p]).sum()),originPathDistQuantiles=np.quantile(a[p],[0,.1,.5,.9,1]).tolist(),insertionPathDistQuantiles=np.quantile(b[p],[0,.1,.5,.9,1]).tolist(),ratioQuantiles=np.quantile(ratio[p],[0,.1,.5,.9,1]).tolist()))
out=dict(scope=__doc__,coarseZeroMatches=bool(np.array_equal(pred,W==0)),coarseZeroMismatch=int((pred!=(W==0)).sum()),rows=rows,sourceOriginPathMm=A.tolist(),sourceInsertionPathMm=B.tolist(),releaseReady=False);print(out);(D/'anterior-proxy-path2100.json').write_text(json.dumps(out,indent=2))
