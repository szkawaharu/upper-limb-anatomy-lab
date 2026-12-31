"""Independent dense decoded source vertex/edge/face-centroid bone audit
for accepted numerical major rigid diagnostic correction. No source
endpoint change, no actual/clinical/release claim."""
from pathlib import Path
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
a=s.index("seed='middle-a105");b=s.index("sr=json.load(open(R/'receipt.json'))",a)
s=s[:a]+"""
seed='major-rigid0.1-a105-h4-1700';tag=seed+'-contactguard1700';P=D/(seed+'-part');A=D/(tag+'-part');r=json.load(open(P/'receipt.json'));q=json.load(open(A/'receipt.json'))
def read(P,file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
X=read(P,'major-source-mm.bin','<f8',r['sourceMmSHA']);F=read(P,'major-faces.bin','<u4',r['facesSHA']);assert q['sourceMmSHA']==r['sourceMmSHA']and q['facesSHA']==r['facesSHA']
U=read(P,'major-decoded.bin','<f8',r['decodedSHA'])/S;V=read(A,'major-decoded.bin','<f8',q['decodedSHA'])/S;E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.r_[x,x[E].mean(1),x[F].mean(1)];X0=sample(X);N=len(X0);Y={'rigid-seed':sample(U),'contact-guard':sample(V)}
"""+s[b:]
s=s.replace("G=Path('../grid1600')","G=Path('../grid1700')").replace("dense-local-h2-bone1630.json","major-rigid-guard-dense1700.json").replace("'dense-h2-'+bone","'major-rigid-dense-'+bone")
exec(compile(s,'major-rigid-guard-dense','exec'))
