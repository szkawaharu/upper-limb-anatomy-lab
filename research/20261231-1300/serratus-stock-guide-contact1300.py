"""Raw-lift stock guide comparator against all 15 other stock meshes.
Same canonical raw source parent identity, no accepted baseline geometry."""
from pathlib import Path
s=Path('research/20261231-1300/serratus-contact1300.py').read_text()
s=s.replace("S0=rd('sourceWorld','<f8',(-1,3))","S0=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);RAW=rd('rawAtlas','<f8',(-1,3));SX=Q(111,20000)")
s=s.replace("def e(v):return tuple(Q.from_float(float(x))for x in v)","def e(v):return tuple(Q.from_float(float(x))for x in v)\n@lru_cache(None)\ndef srce(i):\n a,b,c=[Q(float(x))for x in RAW[i]];return (-(a+14)*SX,Q(17,10)+(c-1341)*SX,(b+72)*SX+Q(2,25))")
s=s.replace("def a0(i):return e(A0[i])","def a0(i):return srce(i) if A0 is S0 else e(A0[i])").replace("def b0(i):return e(B0[i])","def b0(i):return srce(i) if B0 is S0 else e(B0[i])")
s=s.replace("A,FA,PA,A0,G0,ap,af=S,FS,PS,S0,SF,sa,sb;B0,B,FB,bp,bf=getstock(mode)","A,FA,PA,A0,G0,ap,af=guide,SF,np.arange(len(SF)),S0,SF,gpath,spath;B0,B,FB,bp,bf=getstock(mode)")
s=s.replace("jobs=[('self','serratus')]+[(typ,m)for typ in ['LAT','guide']for m in ['fixed','slide']]+[('stock',x['id'])","jobs=[('stock-guide',x['id'])").replace("label+'-contact-summary.json'","label+'-stock-guide-summary.json'").replace("len(rows)==20","len(rows)==15")
exec(compile(s,'same-raw-stock-guide-contact','exec'))
