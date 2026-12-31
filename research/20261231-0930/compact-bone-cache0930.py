"""Lossless face-index plus conservative upward-quantized bound cache.
Do not infer any new candidate clear: reconstruct same source face identities,
each bound dominates its original, and remains under unchanged .1 mm gate."""
from pathlib import Path
import numpy as np,hashlib,json,zstandard as zstd,sys,copy,io,zipfile
H=lambda b:hashlib.sha256(b).hexdigest()
def pack(src,out):
 src=Path(src);out=Path(out);raw=(src/'receipt.json').read_bytes();r=json.loads(raw)
 assert r['allPassed'] and len(r['rows'])==82 and r['summary']['restRelative']['violating']==r['summary']['restRelative']['unresolved']==0
 rows=[];data=io.BytesIO()
 with zipfile.ZipFile(data,'w',zipfile.ZIP_STORED)as z:
  z.writestr('source-receipt.json',raw)
  for a in r['rows']:
   if not a.get('boundFile'):assert not a['candidateOverlap'];continue
   f=src/a['boundFile'];b=f.read_bytes();assert H(b)==a['boundSHA'];x=np.load(f);u=x['upper'];i=x['indices'].astype('<u4')
   assert len(i)==a['candidateOverlap'] and np.all(np.diff(i.astype(np.int64))>0) and np.all(np.isfinite(u)) and np.all((u>=0)&(u<=.1))
   c=np.minimum(np.ceil(np.nextafter(u*100000.,np.inf)),10000).astype('<u2');c[u==0]=0
   v=np.minimum(np.nextafter(c.astype(float)/100000.,np.inf),.1);v[c==0]=0.
   assert np.all(v>=u) and np.all(v<=.1)
   j=np.diff(i,prepend=np.uint32(0)).astype('<u4');x0=j.tobytes()+c.tobytes();s=zstd.ZstdCompressor(level=19).compress(x0);name=a['bone']+'.zst';z.writestr(name,s)
   rows.append({'bone':a['bone'],'faces':len(i),'sourceNPZSHA':H(b),'indicesSHA':H(i.tobytes()),'derivedUpperSHA':H(v.tobytes()),'encodedSHA':H(s),'decodedSHA':H(x0),'name':name,'originalBytes':len(b),'encodedBytes':len(s),'maxUpwardMm':float((v-u).max(initial=0))})
  z.writestr('manifest.json',json.dumps({'scope':__doc__,'sourceReceiptSHA':H(raw),'rows':rows,'candidateSHA':r['candidateSHA'],'rigSHA':r['rigSHA'],'everyUpperDominatesOriginal':True,'noLimitChange':True},indent=2))
 out.write_bytes(data.getvalue());return rows
def restore(archive,out,verify_source=None):
 out=Path(out);out.mkdir(parents=True,exist_ok=True)
 with zipfile.ZipFile(archive)as z:
  assert z.testzip()is None;raw=z.read('source-receipt.json');q=json.loads(z.read('manifest.json'));assert H(raw)==q['sourceReceiptSHA'];r=json.loads(raw);assert r['candidateSHA']==q['candidateSHA'] and r['rigSHA']==q['rigSHA'] and r['allPassed']
  for x in q['rows']:
   a=next(v for v in r['rows']if v['bone']==x['bone']);assert a['boundSHA']==x['sourceNPZSHA'] and a['candidateOverlap']==x['faces'];y=z.read(x['name']);assert H(y)==x['encodedSHA'];b=zstd.ZstdDecompressor().decompress(y);n=x['faces'];assert len(b)==6*n and H(b)==x['decodedSHA']
   j=np.frombuffer(b[:4*n],'<u4');i=np.cumsum(j,dtype=np.uint64).astype('<u4');c=np.frombuffer(b[4*n:],'<u2');v=np.minimum(np.nextafter(c.astype(float)/100000.,np.inf),.1);v[c==0]=0
   assert H(i.tobytes())==x['indicesSHA'] and H(v.tobytes())==x['derivedUpperSHA'] and np.all(v<=.1)
   if verify_source is not None:
    s=Path(verify_source)/a['boundFile'];assert H(s.read_bytes())==x['sourceNPZSHA'];t=np.load(s);assert np.array_equal(i,t['indices']) and np.all(v>=t['upper'])
   dest=out/a['boundFile'];np.savez_compressed(dest,indices=i,upper=v);a['boundSHA']=H(dest.read_bytes())
  r['scope']=__doc__;r['originalReceiptSHA']=q['sourceReceiptSHA'];r['derivedCache']=True;r['proof']={'rows':q['rows'],'everyUpperDominatesOriginal':True,'noLimitChange':True};(out/'receipt.json').write_text(json.dumps(r,indent=2))
 print('verified restored conservative cache',len(q['rows']),'bones with overlapping faces',sum(x['faces']for x in q['rows']))
 return q
if __name__=='__main__':
 cmd=sys.argv[1]
 if cmd=='pack':pack(sys.argv[2],sys.argv[3]);restore(sys.argv[3],sys.argv[4],sys.argv[2])
 elif cmd=='restore':restore(sys.argv[2],sys.argv[3])
