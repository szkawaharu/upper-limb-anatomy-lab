import io,zipfile,json,hashlib,sys,pathlib
P=pathlib.Path;H=lambda b:hashlib.sha256(b).hexdigest()
spec=[('pair','/tmp/pair.zip','211ca837d6a6a43e254b10746583fb551f0530aa7a1bd477de055c1eeb6e0258'),('dual','/tmp/dual.zip','1e9f1428ceca1c16591de6025a7ef885616d397394ade9de1fb23d0b8fb569da')]
for key,file,digest in spec:
 raw=P(file).read_bytes();assert H(raw)==digest;Z=zipfile.ZipFile(io.BytesIO(raw));r=json.loads(Z.read(next(x for x in Z.namelist()if x.endswith('receipt.json'))));assert r['complete'];row=r['rows'][-1];b=Z.read(next(x for x in Z.namelist()if x.endswith(row['candidateFile'])));assert H(b)==row['candidateSha'] and row['fixedRawExact'] and row['extentNonworse'];P('/tmp/'+key+'.f32').write_bytes(b);P('/tmp/'+key+'.sha').write_text(H(b));print(key,H(b),row['quantized'],row['quantizedContact'],row['quantizedPairs'],flush=True)
