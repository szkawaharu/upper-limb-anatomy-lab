"""Exact original upper-trap H24/H6 local nested source partition;
all children retained, shared boundary edge cuts propagated."""
from pathlib import Path
s=Path('research/20261231-1630/local-h2-source1630.py').read_text()
s=s.replace("G=Path('../grid1500'); tag='middle-last-local-h2-1600'; O=G/(tag+'-source1630')","G=Path('../grid1800'); tag='upper132-local-h6-1800'; O=G/(tag+'-source1800')")
s=s.replace("P=D/'middle-canonical-partition-h4-p000'; stem='middle-canonical-partition1430'","P=D/'trap-partition-h24-p001'; stem='trap-source-partition1400'").replace("D/'middle-canonical1430/rawAtlas.f64'","D/'trap/trap-rest-mm.f64'").replace("D/'middle-canonical1430/faces.u32'","D/'trap/trap-faces.u32'")
s=s.replace("x,y,z=[Q(float(x))for x in v];return (-(x+14),Q(17,10)/S+z-1341,y+72+Q(2,25)/S)","return tuple(Q(float(q))for q in v)")
s=s.replace("lo[k]+2*(n[k]-1)","lo[k]+6*(n[k]-1)").replace("(z['lo']-lo4)/4","(z['lo']-lo4)/24").replace("(z['n']-1)//2","(z['n']-1)//4")
s=s.replace("(center[k]-lo[k])/2","(center[k]-lo[k])/6").replace("(p[k]-lo[k])/2","(p[k]-lo[k])/6").replace("(q[k]-lo[k])/2","(q[k]-lo[k])/6").replace("((q[i]-lo[i])-(q[j]-lo[j]))/2","((q[i]-lo[i])-(q[j]-lo[j]))/6")
s=s.replace("LL.append(4)","LL.append(24)").replace("level=2 if i in refined else 4","level=6 if i in refined else 24").replace("if level==2:","if level==6:")
s=s.replace("H4/H2","H24/H6").replace("H4","H24").replace("H2","H6").replace("h4Children","h24Children").replace("H64","H24").replace("bounded 20 mm patch","single 24 mm cube")
exec(compile(s,'upper132-local-source','exec'))
