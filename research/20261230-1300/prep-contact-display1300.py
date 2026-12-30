"""Same original neutral human body: strict rounded before and exact
source-point-conforming candidate after. Exact runtime buffer patch."""
from pathlib import Path
import numpy as np,json,hashlib,io,runpy
R=Path('research/20261230-1300');O=Path('/tmp/contact-display1300');O.mkdir(exist_ok=True);P=Path('/tmp/protected-display1230');H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path('research/20261230-1230/prep-protected-display1230.py',run_name='__main__')
r=json.load(open(R/'contact-display-recovery1300.json'));b=(R/r['archive']).read_bytes();assert H(b)==r['archiveSHA'];q=np.load(io.BytesIO(b));old=json.load(open(P/'manifest.json'));rows=[]
for row in r['rows']:
 mode=row['mode'];v=np.fromfile(P/f'0-rounded-{mode}-lat.f32','<f4').reshape(-1,3);F=np.fromfile(P/f'rounded-{mode}-lat.u32','<u4').reshape(-1,3);assert H(v.tobytes())==row['referenceSHA']and H(F.tobytes())==r['referenceFacesSHA']
 out=[];j=0
 ids=q['faceIndex'];ct=q['faceCount'];ff=q['replacement'];i0=0
 for i,k in zip(ids,ct):
  i,k=int(i),int(k);out.extend(F[i0:i].tolist());out.extend(ff[j:j+k].tolist());j+=k;i0=i+1
 out.extend(F[i0:].tolist());G=np.asarray(out,dtype='<u4');assert j==len(ff)and H(G.tobytes())==r['facesSHA']
 a=v.view('<u4').copy();a[q[mode+'_index']]^=q[mode+'_xor'];V=np.r_[a.view('<f4'),q[mode+'_append']];assert H(V.tobytes())==row['positionSHA']
 for tag,vertices,faces in [('before-'+mode,v,F),('contact-'+mode,V,G)]:
  vf=f'0-{tag}-lat.f32';ffn=f'{tag}-lat.u32';(O/vf).write_bytes(vertices.tobytes());(O/ffn).write_bytes(faces.tobytes());rows.append({'angle':0,'mode':tag,'kind':'lat','v':vf,'f':ffn,'vSHA':H(vertices.tobytes()),'fSHA':H(faces.tobytes()),'vertices':len(vertices),'faces':len(faces)})
(O/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':old['poses'],'modes':[x['mode']for x in rows],'rows':rows,'releaseReady':False},indent=2));print('exact native display rows',len(rows))
