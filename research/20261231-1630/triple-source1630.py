"""Select exact H4/H2 patch children only for original parents touching
non-coarse H4 nodes or local H2 region. Use original H8 partition
otherwise; propagate every H4/H2 original-edge cut to coarse neighbors.
No tolerance, source topology reassignment, or contact claim."""
from pathlib import Path
s=Path('research/20261231-1600/hybrid-source1600.py').read_text()
old="fine[A['parent'][touch]]=True"
new=old+'''
# Replace fine partition with the certified complete H4/H2 surface.
L=G/'middle-last-local-h2-1600-source1630';la=np.load(L/'source.npz');lr=json.load(open(L/'receipt.json'));assert lr['allH4ChildCoverage']and lr['allFineChildrenNestedExact']and lr['allEdgeIncidence2']and lr['allAreaConservedExact'];assert lr['sourceSHA']==H(orig.tobytes())and lr['originalFacesSHA']==H(F0.tobytes());assert H(la['sourceMm'].tobytes())==lr['sourceMmSHA']and H(la['faces'].tobytes())==lr['facesSHA']and H(la['parents'].tobytes())==lr['parentsSHA']
fine[la['parents'][la['levels']==2]]=True
bb=(L/'new-exact.json.gz').read_bytes();assert H(bb)==lr['coordsGzipSHA'];cs=X0+[tuple(Q(v)for v in q)for q in json.loads(gzip.decompress(bb))];assert len(cs)==len(la['sourceMm'])
ix=np.argsort(la['parents'],kind='stable');bs=np.searchsorted(la['parents'][ix],np.arange(len(F0)+1));a4={'a':{'parent':la['parents']},'coords':cs,'idx':ix,'bounds':bs,'faces':la['faces']}
'''
assert old in s;s=s.replace(old,new).replace("fine[A['parent']].sum()","fine[la['parents']].sum()")
s=s.replace("c=edge_points(e,Q(8),B['origin'],B['sourceShape']);f=edge_points(e,Q(4),A['origin'],A['sourceShape']);assert c<=f;edgeFine[e]=f-c","""c=edge_points(e,Q(8),B['origin'],B['sourceShape']);f=edge_points(e,Q(4),A['origin'],A['sourceShape']);l=np.load(G/'middle-last-local-h2-1600.npz');f|=edge_points(e,Q(2),l['lo'],l['n']);assert c<=f;edgeFine[e]=f-c""")
s=s.replace("'fullH4Faces':len(A['faces'])","'fullH4Faces':len(A['faces']),'fullH4H2Faces':len(la['faces'])").replace("'coarse children'","'H8 children'").replace("'reductionPercentVsH4':100*(1-len(F)/len(A['faces']))","'reductionPercentVsFullH4H2':100*(1-len(F)/len(la['faces'])),'reductionPercentVsH4':100*(1-len(F)/len(A['faces']))")
# Preserve exact proof of nesting, all source parent coverage and incidence.
exec(compile(s,'triple-source','exec'))
