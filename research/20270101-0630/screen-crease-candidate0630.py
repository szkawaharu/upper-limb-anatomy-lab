"""Exact shared-source topology screen of all original-planar child edges,
plus original actual-visible witnesses. Pixel visibility of a new
candidate remains unverified until native render."""
from pathlib import Path
import json,numpy as np,hashlib,sys
p=Path('../grid1400');g=Path('../grid0600');base='middle-shoulder-gap-b0130-hybrid';tag=sys.argv[1];S=.00555
def part(tag):
 q=p/(tag+'-part');r=json.load(open(q/'receipt.json'))
 def load(n,d,h):
  a=(q/('middle-'+n+'.bin')).read_bytes();assert hashlib.sha256(a).hexdigest()==r[h];return np.frombuffer(a,d)
 return load('decoded','<f8','decodedSHA').reshape(-1,3)/S,load('faces','<u4','facesSHA').reshape(-1,3),load('parents','<u4','parentSHA')
V,F,pa=part(base);Z,f,b=part(tag);assert np.array_equal(F,f)and np.array_equal(pa,b)
e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);f=np.repeat(np.arange(len(F)),3);o=np.lexsort((e[:,1],e[:,0]));e=e[o];f=f[o];assert np.array_equal(e[::2],e[1::2]);e=e[::2];adj=f.reshape(-1,2);same=pa[adj[:,0]]==pa[adj[:,1]];e=e[same];adj=adj[same]
def angle(V,adj):
 T=V[F];n=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);n/=np.linalg.norm(n,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[adj[:,0]],n[adj[:,1]]),-1,1)))
A=angle(V,adj);B=angle(Z,adj)
wi=json.load(open(g/'middle-visible-crease-witness0600.json'));adj2=np.array([q['adjacentFaces']for q in wi]);a=angle(V,adj2);b=angle(Z,adj2);assert np.max(abs(a-np.array([q['dihedralDeg']for q in wi])))<1e-6
def stats(a,b):
 d=b-a;return dict(points=len(a),improvedOver1=int((d< -1).sum()),worsenedOver1=int((d>1).sum()),maxWorse=float(d.max(initial=0)),maxBetter=float((-d).max(initial=0)),thresholds={str(t):dict(before=int((a>t).sum()),after=int((b>t).sum()),newly=int(((a<=t)&(b>t)).sum()))for t in [20,30,45,60]})
r=dict(scope=__doc__,tag=tag,all=stats(A,B),baselineVisible=stats(a,b),releaseReady=False);print(r)
(g/(tag+'-crease-screen0630.json')).write_text(json.dumps(r,indent=2))
