"""Exact source ear reduction for the current common H12 partition. No
source points, true pins or surface regions changed; only interior fan
vertices removed within exact source parent/material tetra polygons.
Actual split shape, contact and normal/render tests remain independent."""
from pathlib import Path
base=Path('research/20261231-1100/ear-partition1100.py').read_text()
base=base.replace("D/'mixed.npz'","D/'common-source-partition1200.npz'").replace("D/'mixed.json'","D/'common-source-partition1200.json'").replace("D/'mixed-exact.json.gz'","D/'common-source-partition1200-exact.json.gz'")
base=base.replace("O/'mixed.npz',source=X1,faces=F1,parent=P1,tet=T1,baseOrigin=p['baseOrigin'],baseStep=p['baseStep'],group7Origin=p['group7Origin'],group7Step=p['group7Step']","O/'ear-common.npz',source=X1,faces=F1,parent=P1,tet=T1,origin=p['origin'],step=p['step'],sourceShape=p['sourceShape'],sourceSHA=p['sourceSHA']")
base=base.replace("O/'mixed-exact.json.gz'","O/'ear-common-exact.json.gz'").replace("O/'mixed.json'","O/'ear-common.json'")
base=base.replace("'originalGroup7Children':meta['group7Children'],'originalBaseChildren':meta['baseChildren'],","'originalChildFaces':meta['childFaces'],")
base=base.replace("'children':len(F1)","'childFaces':len(F1)")
base=base.replace("labels=np.load('research/20261229-2330/native-lat-source2330.npz');gg=np.where(labels['labels']==9,0,labels['labels']);q['group7Children']=int((gg[labels['F'][P1,0]]==7).sum());q['baseChildren']=len(F1)-q['group7Children'];","mapping=np.r_[np.arange(n0),used].astype('<u4');np.save(O/'retained-map.npy',mapping);q['retainedMapSHA']=H(mapping.tobytes());q['originalSourceVerticesRetained']=n0;")
base=base.replace("(O/'ear-common.json').write_text","q['originalPartitionArraySHA']=q.pop('arraySHA');q['earArraySHA']=H((O/'ear-common.npz').read_bytes());q['originalNewVertices']=q['newVertices'];q['newVertices']=q['vertices']-q['originalSourceVerticesRetained'];q['originalMaxChildren']=q['maxChildren'];q['maxChildren']=int(np.bincount(P1).max());q['sourcePartitionOldEdgeStatisticsScope']='Original un-reduced source partition only';(O/'ear-common.json').write_text")
assert "retained-map.npy" in base
exec(compile(base,'common-source-ear','exec'))
