"""Trace *actual newly exposed bone pixels* for the common-map WebKit
candidates. Same camera/pose/stock and source triangle identity as prior
culling references. Source correspondence is a numerical projected guide,
not exact tissue segmentation or validation. New data are kept separate."""
from pathlib import Path
base=Path('research/20261231-1030/visible-patch-correspondence1030.py').read_text()
start=base.index("variants={'fixed':");end=base.index('rows=[];samples=[]',start)
replacement="""import importlib.util
spec=importlib.util.spec_from_file_location('grid',Path('research/20261231-1000/component-grid1000.py'));gm=importlib.util.module_from_spec(spec);spec.loader.exec_module(gm)
W=Path('../grid1200');C=Path('../grid1230/ci-common');fields={}
for m in ['fixed','slide']:
 label=f'commonrefine-{m}-h12-p000-w2.5';path=W/(label+'.npz');q=json.load(open(W/(label+'.json')));assert H(path.read_bytes())==q['fileSHA'];z=np.load(path);assert H(z['field'].tobytes())==q['fieldSHA'];fields[m]=z
 a=json.load(open(C/m/'isolated-common-proof1200.json'));assert a['rawFramesVerified']==9
def candidate(mode,group,p):
 q=fields[mode];j,w=gm.weights(p.reshape(1,3)/S,q['lo'],q['n'],float(q['step']));return np.einsum('ij,ijk->ik',w,q['field'][j])[0]*S
"""
base=base[:start]+replacement+base[end:]
base=base.replace("image=im(f'{view}-{mode}-normal.png')", "image=np.asarray(Image.open(C/mode/('sequence-0.png' if view=='lateral' else f'90-{view}-{mode}.png')).convert('RGBA'))")
base=base.replace("(idx[:,0]%4==0)&(idx[:,1]%4==0)", "(idx[:,0]%3==0)&(idx[:,1]%3==0)")
base=base.replace("(D/'visible-correspondence1030.json').write_text", "(Path('../grid1230')/'common-visible-correspondence1230.json').write_text")
exec(compile(base,'actual-common-visible-trace','exec'))
