"""Exact dyadic triangle contacts for middle deltoid vs every other visible
muscle and itself, original source pair identity. At 30/135 integrated
mode retains the prior same-body upper trap and moving five exact buffers;
other poses stock body. Static numerical screen."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import numpy as np,json,hashlib,subprocess,sys
D=Path('work0330');A=D/'payload';R=Path('/tmp/stock-trap-high0330');O=Path('work0700/results');a=int(sys.argv[1]);tag=sys.argv[2];mode=sys.argv[3];P=O/f'exact-coupled-{tag}-{a}-{mode}';P.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();root=Path('/tmp/stock-trap0330')if a<=90 else R
keys=[p['id']for p in json.load(open(root/'receipt.json'))['source']];assert len(keys)==17;parts=[];mid='v60DeltMid'
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
m=json.load(open('work0500/render-payload/moving-manifest0500.json'))
for k in keys:
 G=root/'reference'/f'{k}-faces.bin';X=root/'reference'/f'{k}-rest.bin';V=root/f'{k}-{a}.f32';scale=Q(1);dtype='<f4'
 if mode=='integrated':
  q=next((q for q in m['rows']if q['kind']==k and q['angle']==a and 'moving'in q['modes']),None)
  if q:
   V=Path('work0500/render-payload')/q['file'];assert H(V.read_bytes())==q['positionSHA']
   if k=='v59TrapUpper':G=A/'trap-faces.u32';X=A/'trap-rest-mm.f64';scale=S;dtype='<f8'
 if k in (mid,'v60DeltPost','v60DeltAnt') and tag!='stock':V=O/f'{k}-{tag}-{a}.f32'
 f=np.fromfile(G,'<u4').reshape(-1,3);x=np.fromfile(X,dtype).reshape(-1,3);v=np.fromfile(V,'<f4').reshape(-1,3)
 def xq(z,scale):return tuple(Q.from_float(float(t))*scale for t in z)
 parts.append({'id':k,'G':G,'V':V,'F':f,'Xq':[xq(z,scale)for z in x],'Vq':[xq(z,Q(1))for z in v]})
changed={'v60DeltMid','v60DeltPost','v60DeltAnt'};pairs=[(p,q)for i,p in enumerate(parts)for q in parts[i+1:]if p['id']in changed or q['id']in changed]+[(p,p)for p in parts if p['id']in changed];rows=[]
for p,q in pairs:
 k,l=p['id'],q['id'];out=P/f'{k}-{l}.u32';args=[str(D/'strict-broad0330'),str(p['V']),str(p['G'])]
 if p is q:args+=['self',str(out)]
 else:args+=[str(q['V']),str(q['G']),str(out)]
 broad=json.loads(subprocess.check_output(args,text=True));z=np.fromfile(out,'<u4').reshape(-1,2);assert len(z)==broad['exactCandidates'];new=[];inc=[];unc=[];hits=[];counts=Counter()
 for i,j in z:
  i,j=int(i),int(j);f=p['F'][i];g=q['F'][j];ty,_=classifyQ([p['Vq'][v]for v in f],[q['Vq'][v]for v in g]);counts['act-'+ty]+=1
  if ty=='separated':continue
  if ty=='degenerate':unc.append([i,j]);continue
  st,_=classifyQ([p['Xq'][v]for v in f],[q['Xq'][v]for v in g]);counts['src-'+st]+=1;hits.append([i,j,st,ty])
  if st=='separated':new.append([i,j,ty])
  elif st=='degenerate':unc.append([i,j])
  elif {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[st]:inc.append([i,j,st,ty])
 row={'pair':[k,l],'candidateSHAs':[H(p['V'].read_bytes()),H(q['V'].read_bytes())],'counts':dict(counts),'newSourceSeparated':len(new),'increased':len(inc),'unresolved':len(unc),'newWitness':new,'increasedWitness':inc,'unresolvedWitness':unc,'actualHits':hits};rows.append(row);print(tag,a,l,len(new),len(inc),len(unc),len(hits),flush=True);(P/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'angle':a,'mode':mode,'rows':rows,'releaseReady':False},separators=(',',':')))
print('COMPLETE',tag,a,mode,sum(r['newSourceSeparated']for r in rows),sum(r['increased']for r in rows),sum(r['unresolved']for r in rows),flush=True)
