"""Recover logged candidate summary from solver that wrote NPZ but failed
JSON serialization because of variable-name collision. Independent gates
remain mandatory; no missing internal trial history fabricated."""
from pathlib import Path
import ast,json,hashlib
G=Path('../grid0130');D=Path('../grid0100');tag='upper-contact-h3-bidirectional-b0130';lines=(G/'bidirectional-b.log').read_text().splitlines()
def rows(prefix):return [ast.literal_eval(x[len(prefix):]) for x in lines if x.startswith(prefix)]
q={'scope':__doc__,'tag':tag,'trust':.08,'radius':1,'ballHistory':rows('RECIPROCAL ball '),'initial':rows('RECIPROCAL AND FORWARD initial ')[0],'materialTrials':rows('material '),'sampleGuardLog':rows('actual sample guard '),'solverError':'TypeError during JSON serialization (radius variable name collision); candidate written before error','fileSHA':hashlib.sha256((D/(tag+'.npz')).read_bytes()).hexdigest(),'releaseReady':False}
assert q['sampleGuardLog'] and all(x[2]==0 for x in q['sampleGuardLog'][-1]);(G/(tag+'-recovered-solver.json')).write_text(json.dumps(q,indent=2))
