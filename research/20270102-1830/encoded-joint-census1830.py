"""Independent exact rational source-separated triangle census on the
actual decoded split-encoded three-muscle fields. Same original raw faces
and source parent identities; all 14 unchanged stock neighbors and
self/common pairs, no display or clinical acceptance."""
from pathlib import Path
import sys,gzip,json,hashlib,numpy as np,time
CENSUS_SCOPE=__doc__;OUTC=Path('../grid1830/encoded-census');OUTC.mkdir(exist_ok=True);tag=sys.argv[1];deltoid=Path(sys.argv[2]);serratusPrefix=Path(sys.argv[3])
s=Path('research/20270102-1830/joint-serratus-contact1830.py').read_text();s=s[:s.index('# Source-relative clearance')]
# Source paths remain verified, but temporary files are isolated from
# the running numerical comparison. Use actual decoded vertices instead.
s=s.replace("self.fa=G/","self.fa=OUTC/").replace("self.vp=G/","self.vp=OUTC/").replace("out=G/'pairtmp.u32'","out=OUTC/'pairtmp.u32'")
s=s.replace("q=json.loads(subprocess.check_output([exe,str(a.vp),str(a.fa),str(vp),str(fp),str(out)],text=True))","q=json.loads(subprocess.check_output([exe,str(a.vp),str(a.fa),'self',str(out)] if a is b else [exe,str(a.vp),str(a.fa),str(vp),str(fp),str(out)],text=True))")
s=s.replace("if not makeguides:hits[(pa,pb)]=None;continue","if not makeguides:hits[(min(pa,pb),max(pa,pb))if a is b else(pa,pb)]=None;continue")
s=s.replace("return dict(A=a.k,B=k,count=len(hits),unresolved=unc,guides=len(guides)),guides","return dict(A=a.k,B=k,count=len(hits),unresolved=unc,sourceParentPairs=[list(v)for v in sorted(hits)],guides=len(guides)),guides")
exec(compile(s,'encoded-independent-census','exec'))
r=json.load(open(deltoid/'receipt.json'));assert r['allShapeAndOwnersPassed']
for a in surfaces:
 if a.c==0:
  p=deltoid/f'{a.k}-decoded.bin';q=next(x for x in r['rows']if x['id']==a.k);assert H(p.read_bytes())==q['decodedSHA'] and H(a.F.tobytes())==q['facesSHA'] and H(a.pa.astype('<u4').tobytes())==q['parentSHA']
 else:
  p=Path(str(serratusPrefix)+'-decoded.bin');hi=np.fromfile(str(serratusPrefix)+'-hi.bin','<f4');lo=np.fromfile(str(serratusPrefix)+'-lo.bin','<f4');assert np.array_equal(np.fromfile(p,'<f8'),hi.astype(float)+lo)
 a.world=np.fromfile(p,'<f8').reshape(-1,3);a.vp=p;a.Y=a.world/S;assert len(a.world)==len(a.X)
rows=[];ledgers=[]
for i,a in enumerate(surfaces):
 for b in surfaces[i:]:
  q,_=exact_pairs(a,b,True,False);ledgers.append(dict(q));rows.append({k:v for k,v in q.items()if k!='sourceParentPairs'});print(a.k,b.k,q['count'],q['unresolved'],flush=True)
 for b in stock:
  q,_=exact_pairs(a,(b,),False,False);ledgers.append(dict(q));rows.append({k:v for k,v in q.items()if k!='sourceParentPairs'});print(a.k,b,q['count'],q['unresolved'],flush=True)
for a in surfaces:a.rawMesh.close()
q=dict(scope=CENSUS_SCOPE,actualSplitEncodedSourceCensus=True,tag=tag,rows=rows,internalCommon=sum(r['count']for r in rows if r['A'] in ['v60DeltMid','v60DeltPost']and r['B']in ['v60DeltMid','v60DeltPost']),serratusSelf=sum(r['count']for r in rows if r['A']==r['B']=='v58Serratus'),jointDeltoidSerratus=sum(r['count']for r in rows if r['A']!='v58Serratus'and r['B']=='v58Serratus'),otherStock=sum(r['count']for r in rows if r['B']in stock),unresolved=sum(r['unresolved']for r in rows),releaseReady=False);(OUTC/(tag+'.json')).write_text(json.dumps(q,indent=2)+'\n');(OUTC/(tag+'-ledger.json.gz')).write_bytes(gzip.compress(json.dumps(ledgers,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in q.items()if k!='rows'},flush=True)
