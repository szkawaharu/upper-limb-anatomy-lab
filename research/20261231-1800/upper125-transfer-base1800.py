from pathlib import Path
s=Path('research/20261231-1800/upper132-local-base1800.py').read_text().replace('trap-intermediate-132-1500','trap-intermediate-125-1500').replace("tag='upper132-local-h6-1800'","tag='upper125-local-h6-1800'").replace('upper132-local-h6-base-rational1800','upper125-local-h6-base-rational1800').replace('upper132-local-h6-base-receipt1800','upper125-local-h6-base-receipt1800')
exec(compile(s,'upper125-transfer-base','exec'))
G=Path('../grid1800');a=np.load(G/'upper125-local-h6-1800.npz');b=np.load(G/'upper132-local-h6-1800-bonecontact1800.npz');assert np.array_equal(a['fixed'],b['fixed'])and np.array_equal(a['free'],b['free'])
f=(125-120)/(132-120);f=f*f*(3-2*f);Y=a['field']+(b['field']-b['base'])*f;assert np.array_equal(Y[a['fixed']],a['field'][a['fixed']]);q={k:a[k]for k in a.files if k!='field'};np.savez_compressed(G/'upper125-local-h6-transfer1800.npz',field=Y,**q);print('125 transfer amplitude',f,'SHA',H(Y.tobytes()))
