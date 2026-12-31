"""High135 exact mixed-contact near guard on bone-cleared separate H4.
No source owner changes. Keep established geometry and numerical gates;
full dense/continuous surface audit independently required after steps."""
from pathlib import Path
q=Path('research/20261231-1600/middle-near-guard1600.py').read_text()
p=Path('research/20261231-1600/middle-h4-mixed1600.py').read_text()
# First alter the mixed-proxy *embedded source* and avoid assuming the
# prior 105 H4 nullspace field is present.
p=p.replace("if x['angle']==105)","if x['angle']==135)").replace(",nullspaceBasis=z['nullspaceBasis']", "")
# After processed prior wrapper, replace its measured pose/target strings
# before adding the existing mixed and near extensions.
line="assert old in p"
p=p.replace(line,line+"""
p=p.replace("if x['angle']==105)", "if x['angle']==135)").replace("middle-separate-a105-h16-1530.json","middle-high-a135-h16-1830.json")
""")
# Execute only the guard builder, not the outer original wrapper loader.
q=q[q.index("guard=r'''"):]
q=q.replace("if x['angle']==105)","if x['angle']==135)").replace("tag=seed+'-near1600'","tag=seed+'-near1830'")
# Save generated final source for debugging (not a production file).
q=q.replace('HOOK=guard+needle','HOOK=guard+"\\nPath(\'/tmp/middle-high-near-generated1830.py\').write_text(s)\\n"+needle')
exec(compile(q,'middle-high-near','exec'))
