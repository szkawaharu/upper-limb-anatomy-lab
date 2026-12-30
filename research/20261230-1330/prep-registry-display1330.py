"""Verified recovery of same-topology neutral and 0.25-degree fixed/sliding
runtime data from compact Git archives, plus original rig poses."""
from pathlib import Path
import numpy as np, json,hashlib,io,runpy
R=Path('research/20261230-1330');P=Path('/tmp/contact-display1300');O=Path('/tmp/registry-display1330');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
runpy.run_path('research/20261230-1300/prep-contact-display1300.py',run_name='__main__')
def archive(root,r):
 chunks=[]
 for item in r['parts']:
  b=(root/item['file']).read_bytes();assert len(b)==item['bytes']and H(b)==item['sha256'];chunks.append(b)
 b=b''.join(chunks);assert len(b)==r['bytes']and H(b)==r['archiveSHA'];return np.load(io.BytesIO(b))
oldroot=Path('research/20261230-1300');old=json.load(open(oldroot/'local025-display-recovery1300.json'));q=archive(oldroot,old)
F=np.fromfile(P/'contact-fixed-lat.u32','<u4').reshape(-1,3);assert H(F.tobytes())==old['referenceFacesSHA'];out=[];j=0;i0=0
for i,k in zip(q['faceIndex'],q['faceCount']):
 i,k=int(i),int(k);out.extend(F[i0:i]);out.extend(q['replacement'][j:j+k]);j+=k;i0=i+1
out.extend(F[i0:]);priorF=np.asarray(out,dtype='<u4');assert H(priorF.tobytes())==old['facesSHA']and j==len(q['replacement'])
prior={}
for r in old['rows']:
 mode=r['mode'];a=np.fromfile(P/f'0-contact-{mode}-lat.f32','<f4').reshape(-1,3);assert H(a.tobytes())==r['referenceSHA'];u=a.view('<u4').copy();u[q[mode+'_index']]^=q[mode+'_xor'];V=np.r_[u.view('<f4'),q[mode+'_append']];assert H(V.tobytes())==r['positionSHA'];prior[0,mode]=a;prior[.25,mode]=V
rr=json.load(open(R/'registry-display-recovery1330.json'));z=archive(R,rr);assert H(priorF.tobytes())==rr['referenceFacesSHA'];out=[];j=0;i0=0
for i1,i2,k1,k2 in z['ops']:
 i1,i2,k1,k2=map(int,(i1,i2,k1,k2));out.extend(priorF[i0:i1]);out.extend(z['replacement'][j:j+k2-k1]);j+=k2-k1;i0=i2
out.extend(priorF[i0:]);G=np.asarray(out,dtype='<u4');assert H(G.tobytes())==rr['facesSHA']and len(G)==rr['faces']and j==len(z['replacement'])
(O/'lat.u32').write_bytes(G.tobytes());rows=[]
for r in rr['rows']:
 a=r['angle'];mode=r['mode'];key=r['key'];priorV=prior[a,mode];assert H(priorV.tobytes())==r['referenceSHA'];u=priorV.view('<u4').copy();u[z[key+'_index']]^=z[key+'_xor'];V=np.r_[u.view('<f4'),z[key+'_append']];assert H(V.tobytes())==r['positionSHA'];fn=f'{a:g}-{mode}-lat.f32';(O/fn).write_bytes(V.tobytes());rows.append({'angle':a,'mode':mode,'kind':'lat','v':fn,'f':'lat.u32','vSHA':H(V.tobytes()),'fSHA':H(G.tobytes()),'vertices':len(V),'faces':len(G)})
rig=json.load(open(oldroot/'first-dense-rig-bones1300.json'));poses={str(a):{'angle':a,'bones':rig[str(a)]}for a in [0,.25]};(O/'manifest.json').write_text(json.dumps({'scope':__doc__,'poses':poses,'modes':['fixed','slide'],'rows':rows,'releaseReady':False},indent=2));print('exact endpoint rows',len(rows))
