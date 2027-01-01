"""Exact source-separated muscle-parent identity comparisons to prior
rejected broad chart. New contact in a different source location is not
hidden by reduced counts elsewhere."""
from pathlib import Path
import json,gzip,sys
D=Path('../grid1400');G=Path('../grid1130');R=Path('research/20270101-1100');tag=sys.argv[1];P=D/(tag+'-parts');old=json.load(open(R/'shared-contour-sourcefit1100-contact2030.json'));new=json.load(open(P/'contact-receipt2030.json'));rows=[]
for a in new['rows']:
 k,l=a['A'],a['B'];r=next(x for x in old['rows']if x['A']==k and x['B']==l);f=R/f'fresh-{k}--{l}-source-contact-ledger1100.json.gz';g=P/f'{k}--{l}-ledger.json.gz'
 def load(path):return {(x['parentA'],x['parentB'])for x in json.load(gzip.open(path))['witnesses']}
 A=load(f)if f.exists()else set();B=load(g);assert len(A)==r['newSourceSeparatedParentPairs']and len(B)==a['newSourceSeparatedParentPairs'];rows.append(dict(A=k,B=l,prior=len(A),candidate=len(B),added=len(B-A),removed=len(A-B),retained=len(A&B),unresolved=a['unresolved']))
q=dict(scope=__doc__,candidate=tag,rows=rows,totals={k:sum(x[k]for x in rows)for k in ['prior','candidate','added','removed','retained','unresolved']},releaseReady=False);(G/(tag+'-parent-diff.json')).write_text(json.dumps(q,indent=2));print(q['totals'])
