from pathlib import Path
s=Path('research/20261231-1330/compact-symdepth1330.py').read_text().replace('symdepth-native-serratus','guideguard-native-serratus').replace('symdepth-recovery1330','guideguard-recovery1330')
exec(compile(s,'guideguard-compact-recovery','exec'))
