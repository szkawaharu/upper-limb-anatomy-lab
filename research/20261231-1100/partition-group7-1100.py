"""Retain exact rational original-parent partition, only re-partition group7
on the revised material chart. No source triangles removed, global parent
IDs retained, all other source groups are preserved from the previous
independent exact partition. Exact combined evaluation is separate."""
from pathlib import Path
import sys,numpy as np
h=sys.argv[1];phase=sys.argv[2];root=Path('../grid1100');out=root/f'partition-g7-h{h}-p{phase}';out.mkdir(exist_ok=True)
field=np.load(root/f'cont-g7-fixed-h{h}-p{phase}.npz');np.savez(out/'layout.npz',origin=field['lo'],step=field['step'],sourceShape=field['n'],mapped=np.zeros(1))
src=Path('research/20261231-1000/partition16-1000.py').read_text()
src=src.replace("D=Path('../grid1000/partition16')","D=output")
src=src.replace("X=rd('sourceFloat32');F=rd('faces').astype(int);g=np.load(D/sys.argv[1])", "X=rd('sourceFloat32');allF=rd('faces').astype(int);labels=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(allF,labels['F']);grp=np.where(labels['labels']==9,0,labels['labels']);assert np.all(grp[allF]==grp[allF[:,0,None]]);parentIDs=np.flatnonzero(grp[allF[:,0]]==7);F=allF[parentIDs];g=np.load(D/'layout.npz')")
src=src.replace("par=np.asarray(parents,dtype='<u4')","par=parentIDs[np.asarray(parents,dtype='<u4')].astype('<u4')")
src=src.replace("stem='component-source-partition16-1000'","stem='group7-partition1100'")
src=src.replace("'sourceParents':","'sourceParents':")
exec(compile(src,'exact-restricted-partition','exec'),{'output':out})
