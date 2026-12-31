from pathlib import Path
s=Path('research/20261231-1500/trap-contact-onset1500.py').read_text().replace("[110,115,120,125]","[125]").replace('trap-contact-onset1500.json','trap-contact-onset125-1800.json')
exec(compile(s,'upper125-parent','exec'))
