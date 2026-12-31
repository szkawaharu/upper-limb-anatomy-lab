"""Build existing conservative BVH with per-coordinate movement bound.
Padding and projection error stay conservative; pair output is only a
guard superset, not an acceptance classifier."""
from pathlib import Path
import sys,hashlib
P=Path('../recipes1600');s=(P/'strict-triangle-mixed1600.cpp').read_text()
# Prior exact source input bytes in restored archive; replace only
# the near-query limits. Use global margin in world coordinates.
s=s.replace("using V=std::array<double,3>;","using V=std::array<double,3>;\nstatic double margin=0;")
s=s.replace("if(a.hi[k]<b.lo[k]||b.hi[k]<a.lo[k])","if(a.hi[k]+margin<b.lo[k]||b.hi[k]+margin<a.lo[k])")
s=s.replace("return a0-b1>er||b0-a1>er;","double bound=margin*(std::abs(w[0])+std::abs(w[1])+std::abs(w[2])); return a0-b1>er+bound||b0-a1>er+bound;")
s=s.replace("if(argc!=5&&argc!=6)","if(argc!=7)").replace("Mesh A(argv[1],argv[2]);Tree ta(A);","margin=std::stod(argv[6]);assert(margin>=0);Mesh A(argv[1],argv[2]);Tree ta(A);")
# Always use two mesh inputs; format of second mesh chosen from explicit
# prior native and stock variants.
s=s.replace("Mesh B(argv[3],argv[4],false);","std::string typ=argv[3];bool B64=typ.rfind(\"f64:\",0)==0;if(B64)typ=typ.substr(4);Mesh B(typ,argv[4],B64);")
assert 'margin*(std::abs(w[0])' in s and 'argc!=7' in s
Path('../contact1000/near-triangle-guard1600.cpp').write_text(s)
print('source',hashlib.sha256((P/'strict-triangle-mixed1600.cpp').read_bytes()).hexdigest(),'guard',hashlib.sha256(s.encode()).hexdigest())
