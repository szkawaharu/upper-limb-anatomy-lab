"""Contact-first refinement of a rigid diagnostic rhomboid-major seed
with zero source-sampled bone violations. Separate chart, all original
stock weight identities retained. Same-weight skin is soft reference
only; no newly invented owner. Keep exact final upper/middle unchanged,
strict numerical material/mono, all considered bone points and dynamic
near-separation guards; independent decoded exact checks required."""
from pathlib import Path
p=Path('research/20261231-1700/major-shared-boneguard1700.py').read_text();old="exec(compile(s,'major-shared-boneguard','exec'))";exec(compile(p.rsplit(old,1)[0],'major-guard-prep','exec'))
s=s.replace("tag=seed+'-boneguard1700'","tag=seed+'-contactguard1700'")
i=s.index("oldtag='middle-a105");j=s.index("E=np.unique",i);s=s[:i]+"print('No literal source endpoint owner; preserve original stock weights as guide',flush=True)\n"+s[j:]
s=s.replace("t.Y=X+v[parent]-c[parent];t.target=(t.Y*S).astype('<f4')","""rig0=p0['meta']['bones']['scapula'];rr0=Rotation.from_quat(rig0['q']);tx=lambda a:rr0.apply(a-np.asarray(rig0['rest'])/S)+np.asarray(rig0['p'])/S
t.Y=X+(tx(X)-X)*w[parent,None];t.target=(t.Y*S).astype('<f4')""")
# Both checked muscle meshes are true native split payloads, not stock.
s=s.replace("if k=='v59TrapUpper':","if k in ['v59TrapUpper','v59TrapMiddle']:")
s=s.replace("v=(O/'v59TrapUpper-decoded.bin').read_bytes();f=(O/'v59TrapUpper-faces.bin').read_bytes();pb=np.fromfile(O/'v59TrapUpper-parents.bin','<u4')","v=(O/(k+'-decoded.bin')).read_bytes();f=(O/(k+'-faces.bin')).read_bytes();pb=np.fromfile(O/(k+'-parents.bin'),'<u4')")
s=s.replace("bp=self.O/'v59TrapUpper-decoded.bin';bf=self.O/'v59TrapUpper-faces.bin';pb=np.fromfile(self.O/'v59TrapUpper-parents.bin','<u4')","bp=self.O/(k+'-decoded.bin');bf=self.O/(k+'-faces.bin');pb=np.fromfile(self.O/(k+'-parents.bin'),'<u4')")
s=s.replace("if k in ['v58RhomboidMajor','v59TrapMiddle']:continue","if k=='v58RhomboidMajor':continue")
s=s.replace("neighbors=[Neighbor(k)for k in ['v58RhomboidMinor','v58Serratus'] if json.load(gzip.open(D/(seed+'-parts')/('v58RhomboidMajor--'+k+'-ledger.json.gz')))['witnesses']]","neighbors=[Neighbor(x['id'])for x in sr['source']if x['id']!='v58RhomboidMajor' and json.load(gzip.open(D/(seed+'-parts')/('v58RhomboidMajor--'+x['id']+'-ledger.json.gz')))['witnesses']]")
s=s.replace("GG+=(4./12)*G","GG+=(30./12)*G").replace("+4*contactLoss","+30*contactLoss")
s=s.replace("+.6*fl","+.15*fl").replace("+.6*scatter","+.15*scatter")
s=s.replace("oldChartNodes=z['oldChartNodes']","sourceWeightSHA=np.array(H(w.tobytes()))")
# Strong contact reduction and no new sampled bone relative to the safe seed.
s=s.replace("and v['contactProxyLoss']<=q['contactProxyLoss']+1e-7:","and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:")
exec(compile(s,'major-rigid-contactguard','exec'))
