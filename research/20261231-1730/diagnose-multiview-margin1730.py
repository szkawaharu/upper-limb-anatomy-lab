from pathlib import Path
p=Path('research/20261231-1730/diagnose-multiview-step1730.py').read_text()
p=p.replace("tag=seed+'-diagnose1730'","tag=seed+'-diagnosemargin1730'")
i=p.index("exec(compile(base,'diagnose-multiview-step','exec'))")
p=p[:i]+'''
base=base.replace(needle,needle+"\\ns=s.replace(\\\"G,{},trust,.0005)\\\",\\\"G,{},trust,.004)\\\")")
'''+p[i:]
exec(compile(p,'diagnose-multiview-margin','exec'))
