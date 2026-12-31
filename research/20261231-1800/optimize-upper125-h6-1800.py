from pathlib import Path
p=Path('research/20261231-1800/optimize-upper132-h6-fast1800.py').read_text()
needle="exec(compile(s,'optimize-upper132-h6-fast','exec'))"
p=p.replace(needle,'''s=s.replace("/tmp/stock-component1000","/tmp/stock-component125-1800").replace("if x['angle']==132","if x['angle']==125").replace("tag=seed+'-fast1800'","tag=seed+'-onsetfix1800'")
exec(compile(s,'optimize-upper125-h6','exec'))''')
exec(compile(p,'upper125-wrapper','exec'))
