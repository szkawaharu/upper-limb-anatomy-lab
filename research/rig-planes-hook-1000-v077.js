/* Actual original shoulder rig evaluation across nominal planes and atlas-axis proxy angles.
 The proxy is GH-to-EL superior direction against torso world +Y, not measured ISB axes. */
window.__qaRigPlanes={
 pose(elev,plane){
  const q=shoulderPoseFor(elev,plane,0,settings.sync);const superior=norm(sub(realAnchors.GH,realAnchors.EL));const dir=qr(q.qH,superior);const proxy=Math.acos(clamp(dot(dir,[0,1,0]),-1,1))*180/Math.PI;
  return {nominalElev:elev,plane,proxyHT:proxy,bones:{clavicle:{q:[...q.qC],p:[...q.SC],rest:[...realAnchors.SC]},scapula:{q:[...q.qS],p:[...q.AC],rest:[...realAnchors.AC]},humerus:{q:[...q.qH],p:[...q.GH],rest:[...realAnchors.GH]}},guide:$('v61Scap').checked,sync:settings.sync,backend:$('rigBackend')?.value||'auto',atlasGH:[...realAnchors.GH],atlasEL:[...realAnchors.EL],scale:atlasScale}
 },
 sweep(planes=[0,30,45,90]){
  const out=[];
  for(const plane of planes){
   const samples=[];for(let a=0;a<=130;a++)samples.push(this.pose(a,plane));const proxy=samples.map(r=>r.proxyHT);
   const brackets={};const nominal={};for(const target of [50,55,90]){
    nominal[target]=samples[target];let i=proxy.findIndex((a,j)=>j>0&&proxy[j-1]<=target&&a>=target&&a>proxy[j-1]);
    if(i<1){brackets[target]={qualified:false,reason:'no ascending nominal model bracket'};continue}
    let lo=i-1,hi=i;for(let k=0;k<24;k++){const mid=(lo+hi)/2;if(this.pose(mid,plane).proxyHT<target)lo=mid;else hi=mid}
    const m=this.pose((lo+hi)/2,plane);brackets[target]={qualified:Math.abs(m.proxyHT-target)<1e-5,bracket:[i-1,i],proxyBracket:[proxy[i-1],proxy[i]],pose:m}
   }
   out.push({plane,range:[Math.min(...proxy),Math.max(...proxy)],neutral:proxy[0],nominal,brackets,monotonicViolations:proxy.slice(1).filter((a,i)=>a<proxy[i]-1e-5).length})
  }return out
 }
};
