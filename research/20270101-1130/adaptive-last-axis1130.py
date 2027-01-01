"""Diagnose last unsatisfied representative plane with intermediate
orientation choices. Only linear feasibility and source-linked plane
metadata; never save displacement or generate a candidate shape."""
from pathlib import Path
import json,gzip,sys,os,subprocess,numpy as np,hashlib
G=Path('../grid1130');R=Path('/tmp/stock-midpoint0030');D=Path('../grid1400');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));S=.00555
a=json.load(gzip.open(G/(tag+'-dynamic-separating-guides.json.gz')));b=json.load(gzip.open(G/(tag+'-source-coherent-guides.json.gz')));c=json.load(gzip.open(G/(tag+'-adaptive-plane-guides.json.gz')));r=json.load(open(G/(tag+'-plane-feasibility-adaptive-plane-guides-full-three.json')))['rows'][0];assert len(r['slackIndices'])==1;i=r['slackIndices'][0]['guide'];q=c[i]
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
X=np.array(q['sourceVerticesMm']);j,w=weights(X,z['lo'],z['n'],float(z['step']));Y=np.einsum('ij,ijk->ik',w,z['field'][j]);sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);k=q['neighbor'];st=next(x for x in sr['source']if x['id']==k);F=np.fromfile(R/'reference'/st['files']['faces']['name'],'<u4').reshape(-1,3);V=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;U=V[F[q['neighborParent']]];A=np.array(a[i]['planeAxis']);B=np.array(b[i]['planeAxis']);theta=np.arccos(np.clip(A@B,-1,1));assert theta>1e-6 and theta<np.pi-1e-6
out=[];best=q;rank=r['slackSumMm']
for t in [.25,.5,.75]:
 axis=(np.sin((1-t)*theta)*A+np.sin(t*theta)*B)/np.sin(theta);axis/=np.linalg.norm(axis);plane=float((U@axis).min()-.05);new=dict(q,planeAxis=axis.tolist(),planeUpperMm=plane,proposedCorrectionMm=np.maximum(Y@axis-plane,0).tolist(),intermediateFraction=t);trial=c.copy();trial[i]=new;kind=f'last-axis-{str(t).replace(".","p")}';p=G/(tag+'-'+kind+'.json.gz');p.write_bytes(gzip.compress(json.dumps(trial,separators=(',',':')).encode(),mtime=0))
 env=dict(os.environ,QA_GUIDE_KIND=kind,QA_VARIANT='full-three',QA_LP_TIME='20',OPENBLAS_NUM_THREADS='1');v=subprocess.run([sys.executable,'research/20270101-1130/muscle-plane-feasibility1130.py',tag],env=env,capture_output=True,text=True);assert v.returncode==0,v.stderr;q0=json.load(open(G/(tag+'-plane-feasibility-'+kind+'-full-three.json')))['rows'][0];out.append(dict(fraction=t,trial=q0));print(t,q0.get('slackSumMm'),q0.get('guidesNonzeroSlack'),flush=True)
 if q0['success']and q0['slackSumMm']<rank:rank=q0['slackSumMm'];best=new
 p.unlink()
 if rank<1e-6:break
chosen=c.copy();chosen[i]=best;data=gzip.compress(json.dumps(chosen,separators=(',',':')).encode(),mtime=0);(G/(tag+'-adaptive-intermediate-guides.json.gz')).write_bytes(data);res=dict(scope=__doc__,tag=tag,guide=i,priorSlack=r['slackSumMm'],bestSlack=rank,rows=out,chosenArchiveSHA=hashlib.sha256(data).hexdigest(),releaseReady=False);(G/(tag+'-adaptive-intermediate-feasibility.json')).write_text(json.dumps(res,indent=2));print(res)
