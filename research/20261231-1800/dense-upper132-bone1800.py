"""132-degree source-relative decoded surface point audit, all82 closed
bones, original and prior boneguard upper trapezius. Retain source
correspondence; not full surface or clinical clearance."""
from pathlib import Path
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
a=s.index("seed='middle-a105");b=s.index("sr=json.load(open(R/'receipt.json'))",a)
s=s[:a]+"""
seed='trap-intermediate-132-1500';tag=seed+'-boneguard'
import sys
if len(sys.argv)>1:tag=sys.argv[1]
P=D/(seed+'-part');A=D/(tag+'-part');r=json.load(open(P/'receipt.json'));q=json.load(open(A/'receipt.json'))
def read(P,file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
X=read(P,'trap-source-mm.bin','<f8',r['sourceMmSHA']);F=read(P,'trap-faces.bin','<u4',r['facesSHA']);assert q['sourceMmSHA']==r['sourceMmSHA'] and q['facesSHA']==r['facesSHA']
U=read(P,'trap-decoded.bin','<f8',r['decodedSHA'])/S;V=read(A,'trap-decoded.bin','<f8',q['decodedSHA'])/S
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.r_[x,x[E].mean(1),x[F].mean(1)];X0=sample(X);N=len(X0);Y={'original':sample(U),'candidate':sample(V)}
"""+s[b:]
s=s.replace("G=Path('../grid1600')","G=Path('../grid1800')").replace("if x['angle']==105","if x['angle']==132").replace("angle=105","angle=132").replace("dense-h2-","dense-upper132-").replace("dense-local-h2-bone1630.json","dense-upper132-bone1800.json")
exec(compile(s,'dense-upper132-bone','exec'))
