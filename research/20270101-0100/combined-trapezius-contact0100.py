"""Check exact mutual source-separated parent pairs of separately optimized
upper H6 and middle H2 fields together. This is not full body or rendering."""
from pathlib import Path
import json,hashlib,os,subprocess,gzip,sys
D=Path('../grid1400');G=Path('../grid0100');R=Path('research/20270101-0100');H=lambda b:hashlib.sha256(b).hexdigest()
mid=sys.argv[1];up=sys.argv[2];alias='middle-combined-'+mid.replace('middle-trap-localh2-','')+'-'+up.replace('upper-contact-h6-','')
P=D/(up+'-part');q=json.load(open(P/'receipt.json'));u=next(x for x in json.load(open(G/'actual-neighbors0100.json'))['neighbors']if x['muscle']=='v59TrapUpper');before=u['id'];f={}
for k,fn,t,h in [('source','trap-source-original.bin','<f8','sourceSHA'),('source-faces','trap-source-faces.bin','<u4','sourceFacesSHA'),('positions','trap-decoded.bin','<f8','decodedSHA'),('faces','trap-faces.bin','<u4','facesSHA'),('parents','trap-parents.bin','<u4','parentSHA')]:
 p=P/fn;sha=H(p.read_bytes());assert sha==q[h];f[k]=dict(path=str(p),hash=sha,dtype=t)
u=dict(u,id='v59TrapUpper_'+f['positions']['hash'][:12],files=f);(G/'combined-trap-neighbors0100.json').write_text(json.dumps(dict(neighbors=[u]),indent=2));(D/(alias+'-part')).symlink_to((D/(mid+'-part')).resolve()) if not(D/(alias+'-part')).exists() else None
s=(R/'middle-actual-audit0100.py').read_text().replace('actual-neighbors0100.json','combined-trap-neighbors0100.json')
p=G/'combined-trap-audit.py';p.write_text(s)
subprocess.run([sys.executable,str(p),alias],check=True)
base='middle-trap-localh2-base0100';a=json.load(gzip.open(G/(base+'-actual-audit')/(before+'-ledger.json.gz')));b=json.load(gzip.open(G/(alias+'-actual-audit')/(u['id']+'-ledger.json.gz')));pairs=lambda r:{(x['parentA'],x['parentB'])for x in r['witnesses']};A,B=pairs(a),pairs(b);out=dict(scope=__doc__,mid=mid,upper=up,basePairs=len(A),combinedPairs=len(B),added=len(B-A),removed=len(A-B),newPairs=sorted(B-A),removedPairs=sorted(A-B),unresolved=b['unresolved'],releaseReady=False);(G/'combined-trap-mutual0100.json').write_text(json.dumps(out,indent=2));print(out)
