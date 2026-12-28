import io,zipfile,json,hashlib,sys,pathlib
P=pathlib.Path;H=lambda b:hashlib.sha256(b).hexdigest()
spec=[('surface','/tmp/surface.zip','8e349b47c28da8db54248047d1641715cc39f35704cd9572d6c40bd993f35b85'),('refresh','/tmp/refresh.zip','dafbb3ccb207569c8e2f90526af38bc00160b4e9665d86c108ada56a8f1a9cf2')]
for key,file,digest in spec:
 raw=P(file).read_bytes();assert H(raw)==digest;Z=zipfile.ZipFile(io.BytesIO(raw));r=json.loads(Z.read(next(x for x in Z.namelist()if x.endswith('receipt.json'))));assert r['complete'];row=r['rows'][-1];b=Z.read(next(x for x in Z.namelist()if x.endswith(row['candidateFile'])));assert H(b)==row['candidateSha'] and row['fixedRawExact'] and row['extentNonworse'];P('/tmp/'+key+'.f32').write_bytes(b);P('/tmp/'+key+'.sha').write_text(H(b));print(key,H(b),row['quantized'],row['quantizedContact'],row['quantizedPairs'],flush=True)
