from pathlib import Path
s=Path('research/20261231-1330/contact-and-bone1330.py').read_text().replace('symdepth-native-serratus','guideguard-native-serratus').replace('symdepth-lat-stock-summary','guideguard-lat-stock-summary').replace('symdepth-bone-{mode}-1330.json','guideguard-bone-{mode}-1330.json')
exec(compile(s,'guideguard-independent-contact-bone','exec'))
