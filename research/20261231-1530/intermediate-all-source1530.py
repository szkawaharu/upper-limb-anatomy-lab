"""Independent first-source-muscle attribution for actual newly exposed
bone rays on all five intermediate views. No clinical or release claim."""
from pathlib import Path
s=Path('research/20261231-1430/shoulder-all-source1430.py').read_text().replace("OUT=D/'actual-trap-result';IMG=OUT","OUT=Path('../grid1500/intermediate-actual');IMG=OUT").replace("p=D/('actual-trap-lower-result/lower-ray1430.json' if scope=='lower'else 'actual-trap-result/high-ray1430.json')","p=Path('../grid1500/intermediate-actual/intermediate-ray1530.json')").replace("D/f'{scope}-all-source1430.json'","Path('../grid1500/intermediate-all-source1530.json')")
exec(compile(s,'intermediate-all-source','exec'))
