"""Exact rational source-separated triangle parent census for actual
split-encoded deltoid and local H3/H12 serratus geometry. Check self,
common and other stock muscles, compare verified parent identities.
This is not a browser or physical-device test."""
from pathlib import Path
import sys,gzip,json,numpy as np
CENSUS_SCOPE=__doc__;OUTC=Path('../grid1900/encoded-child-census');OUTC.mkdir(exist_ok=True);tag=sys.argv[1];deltoid=Path(sys.argv[2]);serratus=Path(sys.argv[3])
s=Path('research/20270102-1900/hybrid-contact-feedback1900.py').read_text();s=s[:s.index('# Conservative near-pair guard')]
s=s.replace("self.fa=G/","self.fa=OUTC/").replace("self.vp=G/","self.vp=OUTC/").replace("out=G/'pairtmp.u32'","out=OUTC/'pairtmp.u32'")
s=s.replace("q=json.loads(subprocess.check_output([exe,str(a.vp),str(a.fa),str(vp),str(fp),str(out)],text=True))","q=json.loads(subprocess.check_output([exe,str(a.vp),str(a.fa),'self',str(out)] if a is b else [exe,str(a.vp),str(a.fa),str(vp),str(fp),str(out)],text=True))")
s=s.replace("if not makeguides:hits[(pa,pb)]=None;continue","if not makeguides:hits[(min(pa,pb),max(pa,pb))if a is b else(pa,pb)]=None;continue")
exec(compile(s,'encoded-hybrid-census','exec'))
rd=json.load(open(deltoid/'receipt.json'));rs=json.load(open(serratus/'receipt.json'));assert rd['allShapeAndOwnersPassed']and rs['edgeViolations']==rs['areaViolations']==rs['degenerate']==0
for a in surfaces:
 if a.c==0:
  p=deltoid/f'{a.k}-decoded.bin';q=next(x for x in rd['rows']if x['id']==a.k)
  assert H(p.read_bytes())==q['decodedSHA'] and H(a.F.tobytes())==q['facesSHA'] and H(a.pa.astype('<u4').tobytes())==q['parentSHA']
 else:
  p=serratus/'decoded.bin';hi=np.fromfile(serratus/'hi.bin','<f4');lo=np.fromfile(serratus/'lo.bin','<f4');assert np.array_equal(np.fromfile(p,'<f8'),hi.astype(float)+lo) and H(p.read_bytes())==rs['decodedSHA'] and H(a.F.tobytes())==rs['facesSHA'] and H(a.pa.astype('<u4').tobytes())==rs['parentsSHA']
 a.world=np.fromfile(p,'<f8').reshape(-1,3);a.vp=p;a.Y=a.world/S;assert len(a.world)==len(a.X)
rows=[];ledgers=[]
for i,a in enumerate(surfaces):
 for b in surfaces[i:]:
  q,_=exact_pairs(a,b,True,False);ledgers.append(dict(q));rows.append({k:v for k,v in q.items()if k not in ['parentPairs','childPairs']});print(a.k,b.k,q['count'],q['unresolved'],flush=True)
 for b in stock:
  q,_=exact_pairs(a,(b,),False,False);ledgers.append(dict(q));rows.append({k:v for k,v in q.items()if k not in ['parentPairs','childPairs']});print(a.k,b,q['count'],q['unresolved'],flush=True)
for a in surfaces:a.rawMesh.close()
q=dict(scope=CENSUS_SCOPE,tag=tag,rows=rows,internalCommon=sum(x['count']for x in rows if x['A'] in ['v60DeltMid','v60DeltPost']and x['B']in ['v60DeltMid','v60DeltPost']),serratusSelf=sum(x['count']for x in rows if x['A']==x['B']=='v58Serratus'),joint=sum(x['count']for x in rows if x['A']!='v58Serratus'and x['B']=='v58Serratus'),otherStock=sum(x['count']for x in rows if x['B']in stock),unresolved=sum(x['unresolved']for x in rows),childContacts=sum(len(x.get('childPairs',[]))for x in ledgers),releaseReady=False)
(OUTC/(tag+'.json')).write_text(json.dumps(q,indent=2)+'\n');(OUTC/(tag+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(ledgers,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in q.items()if k!='rows'},flush=True)
