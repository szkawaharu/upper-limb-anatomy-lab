"""Greedy two-axis linear feasibility study. Select per-witness current
minimum translation vs source-coherent orientation by relative slack,
without generating/storing a new deformed shape."""
from pathlib import Path
import os,sys,json,gzip,hashlib,subprocess,time
G=Path('../grid1130');tag=sys.argv[1];start=time.time()
def load(kind):return json.load(gzip.open(G/(tag+'-'+kind+'.json.gz')))
def save(kind,a):
 b=gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0);(G/(tag+'-'+kind+'.json.gz')).write_bytes(b);return hashlib.sha256(b).hexdigest()
def solve(kind):
 env=dict(os.environ,QA_GUIDE_KIND=kind,QA_VARIANT='full-one',QA_LP_TIME='15',OPENBLAS_NUM_THREADS='1');p=subprocess.run([sys.executable,'research/20270101-1130/muscle-plane-feasibility1130.py',tag],env=env,capture_output=True,text=True);print(p.stdout[-800:],flush=True);assert p.returncode==0,p.stderr;return json.load(open(G/(tag+'-plane-feasibility-'+kind+'-full-one.json')))['rows'][0]
A=load('dynamic-separating-guides');B=load('source-coherent-guides');best=load('adaptive-plane-guides');q=json.load(open(G/(tag+'-plane-feasibility-adaptive-plane-guides-full-one.json')))['rows'][0];rows=[];idx=[x['guide']for x in sorted(q['slackIndices'],key=lambda x:-x['slackMm'])]
for i in idx:
 if time.time()-start>90:break
 trial=best.copy();trial[i]=B[i]if best[i]['planeAxis']==A[i]['planeAxis']else A[i];kind=f'adaptive-trial-{i}';save(kind,trial);r=solve(kind);ok=r['success'] and r.get('slackSumMm',float('inf'))<q['slackSumMm']-.001;rows.append(dict(guide=i,accepted=ok,trialSlack=r.get('slackSumMm'),beforeSlack=q['slackSumMm'],trialNonzero=r.get('guidesNonzeroSlack')))
 if ok:best=trial;q=r
 (G/(tag+'-'+kind+'.json.gz')).unlink(missing_ok=True)
save('adaptive-refined-guides',best);out=dict(scope=__doc__,tag=tag,rows=rows,final=q,releaseReady=False);(G/(tag+'-adaptive-refined-feasibility.json')).write_text(json.dumps(out,indent=2));print(out)
