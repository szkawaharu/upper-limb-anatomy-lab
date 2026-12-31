"""Known source-index bone point nonregression proposal: protect signed
tangent planes for currently non-adverse sampled points near trust region.
Independent actual signed-depth check is required on each trial. This is
not surface-triangle clearance; source owner points remain unchanged."""
import numpy as np
def make(m,bones):
 def extra(Y,trust,inequality,off):
    pv=bones.points(Y);raw=m.pr-np.einsum('ij,ij->i',m.pn,pv)
    # Dynamic tangent gradient normalized; protect the source+.08 reserve
    # where already satisfied, and .02 additional tolerance only for points
    # currently within the unchanged .1 acceptance band.
    threshold=np.where(raw<=0.,0.,.02);slack=threshold-raw
    kin=(bones.lastDP<=.02)&(slack>=0)&(slack<np.sqrt(3)*trust)&(np.linalg.norm(m.pn,axis=1)>.5)
    n=0
    for c,(s,j,w,t,pj,pw) in m.maps.items():
      for k in np.flatnonzero(kin[t]):
       row=t[k];room=slack[row];reserve=min(.001,.5*room)
       cols=(3*(pj[k]+off[c])[:,None]+np.arange(3)).ravel()
       inequality(cols,(-pw[k,:,None]*m.pn[row]).ravel(),float(room-reserve));n+=1
    return {'knownAdverse':int((bones.lastDP>.02).sum()),'protectedRows':n,'trustMm':float(trust)}
 return extra
