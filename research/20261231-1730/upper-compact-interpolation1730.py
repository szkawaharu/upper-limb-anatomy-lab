from pathlib import Path
s=Path('research/20261231-1700/fancompact-interpolation1700.py').read_text().replace("middle-last-local-h2-1600-combined-adaptive1630","trap-intermediate-105-1500-rayfit1530").replace("middle-adaptive-fancompact-1700","trap-intermediate-105-fancompact1730").replace("middle-","trap-").replace("G=Path('../grid1700')","G=Path('../grid1730')").replace("fan-remap1700.npz","upper-fan-remap1730.npz")
a=s.index("vp=np.fromfile");b=s.index(";vis=np.isin(ids,vp)",a);s=s[:a]+"vp=np.fromfile('../grid1730/visible-upper-parent1730.u32','<u4')"+s[b:]
s=s.replace("fancompact-interpolation-angles1700.npz","upper-fancompact-interpolation-angles1730.npz").replace("fancompact-interpolation1700.json","upper-fancompact-interpolation1730.json")
s=s.replace('assert np.all(l>0);return (x/l[:,None])','return (x/np.where(l>0,l,1)[:,None])')
exec(compile(s,'upper-compact-interpolation','exec'))
