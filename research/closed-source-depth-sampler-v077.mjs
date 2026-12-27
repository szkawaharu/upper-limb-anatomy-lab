/** Research-only unsigned nearest-distance / multi-ray interior sampler.
 * This is NOT a whole-triangle or continuous penetration certificate. Require
 * independent exact closed source topology before instantiating on anatomy.
 * Ambiguous rays are unresolved, not silently treated as outside. */
const sub=(a,b)=>a.map((x,i)=>x-b[i]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,t)=>a.map(x=>x*t),n2=a=>dot(a,a);
const eps=1e-9,edgeGuard=1e-8,boundaryGuard=1e-7;
function segmentDistance2(p,a,b){const v=sub(b,a),d=n2(v),t=d?Math.max(0,Math.min(1,dot(sub(p,a),v)/d)):0;return n2(sub(p,add(a,mul(v,t))))}
function triangleDistance2(p,a,b,c){const u=sub(b,a),v=sub(c,a),w=sub(p,a),uu=dot(u,u),vv=dot(v,v),uv=dot(u,v),wu=dot(w,u),wv=dot(w,v),den=uu*vv-uv*uv;if(den>1e-18){const s=(wu*vv-wv*uv)/den,t=(wv*uu-wu*uv)/den;if(s>=0&&t>=0&&s+t<=1)return n2(sub(w,add(mul(u,s),mul(v,t))))}return Math.min(segmentDistance2(p,a,b),segmentDistance2(p,b,c),segmentDistance2(p,c,a))}
function triangleBounds(t){return [0,1,2].map(k=>[Math.min(...t.map(p=>p[k])),Math.max(...t.map(p=>p[k]))])}
const boxDist2=(p,b)=>b.reduce((s,[lo,hi],k)=>s+(p[k]<lo?(p[k]-lo)**2:p[k]>hi?(p[k]-hi)**2:0),0);
function rayBox(p,d,b){let lo=0,hi=Infinity;for(let k=0;k<3;k++){if(Math.abs(d[k])<eps){if(p[k]<b[k][0]-eps||p[k]>b[k][1]+eps)return false;continue}const a=(b[k][0]-eps-p[k])/d[k],c=(b[k][1]+eps-p[k])/d[k];lo=Math.max(lo,Math.min(a,c));hi=Math.min(hi,Math.max(a,c));if(hi<lo)return false}return hi>eps}
function rayTriangle(p,d,t){
 const u=sub(t[1],t[0]),v=sub(t[2],t[0]),h=cross(d,v),det=dot(u,h),normal=cross(u,v);
 if(Math.abs(det)<eps){const nn=Math.hypot(...normal);return nn>0&&Math.abs(dot(sub(p,t[0]),normal)/nn)<=boundaryGuard?{ambiguous:true}:null}
 const s=sub(p,t[0]),a=dot(s,h)/det,q=cross(s,u),b=dot(d,q)/det,r=dot(v,q)/det;
 if(r< -boundaryGuard||a< -edgeGuard||b< -edgeGuard||a+b>1+edgeGuard)return null;
 if(r<=boundaryGuard||a<=edgeGuard||b<=edgeGuard||1-a-b<=edgeGuard)return {ambiguous:true};
 return {t:r};
}
const directions=[[1,.221,.379],[.157,1,.293],[.193,.313,1],[1,-.411,.173],[.227,1,-.391]].map(d=>mul(d,1/Math.hypot(...d)));
function makeDepthSampler(triangles){
 if(!Array.isArray(triangles)||!triangles.length||triangles.some(t=>!Array.isArray(t)||t.length!==3||t.some(p=>!Array.isArray(p)||p.length!==3||p.some(x=>!Number.isFinite(x)))||Math.hypot(...cross(sub(t[1],t[0]),sub(t[2],t[0])))<=eps))throw Error("invalid sampling triangles");
 const boxes=triangles.map(triangleBounds),centers=boxes.map(b=>b.map(x=>(x[0]+x[1])*.5));
 function make(ids){const b=[0,1,2].map(()=>[Infinity,-Infinity]);for(const i of ids)for(let k=0;k<3;k++){b[k][0]=Math.min(b[k][0],boxes[i][k][0]);b[k][1]=Math.max(b[k][1],boxes[i][k][1])}if(ids.length<=12)return {b,ids};let axis=0;for(let k=1;k<3;k++)if(b[k][1]-b[k][0]>b[axis][1]-b[axis][0])axis=k;ids.sort((a,c)=>centers[a][axis]-centers[c][axis]||a-c);const m=ids.length>>1;return {b,left:make(ids.slice(0,m)),right:make(ids.slice(m))}}
 const root=make(Array.from({length:triangles.length},(_,i)=>i));
 function nearest2(p){let best=Infinity;function trace(t){if(boxDist2(p,t.b)>best)return;if(t.ids){for(const i of t.ids)if(boxDist2(p,boxes[i])<=best)best=Math.min(best,triangleDistance2(p,...triangles[i]));return}const a=t.left,b=t.right;if(boxDist2(p,a.b)<=boxDist2(p,b.b)){trace(a);trace(b)}else{trace(b);trace(a)}}trace(root);return best}
 function parity(p,d){
  let count=0,ambiguous=false;function visit(t){if(ambiguous||!rayBox(p,d,t.b))return;if(t.ids){for(const i of t.ids){if(!rayBox(p,d,boxes[i]))continue;const r=rayTriangle(p,d,triangles[i]);if(r?.ambiguous){ambiguous=true;return}if(r)count++}}else{visit(t.left);visit(t.right)}}
  visit(root);return ambiguous?null:count%2;
 }
 function depth(p){
  if(!Array.isArray(p)||p.length!==3||p.some(x=>!Number.isFinite(x)))throw Error("invalid sample point");
  if(p.some((x,k)=>x<root.b[k][0]-boundaryGuard||x>root.b[k][1]+boundaryGuard))return {depth:0,inside:false,resolved:true,reason:"outside bounding box"};
  const valid=[];for(const d of directions){const r=parity(p,d);if(r!==null)valid.push(r)}
  if(valid.length>=3&&valid.every(x=>x===valid[0])){
   if(!valid[0])return {depth:0,inside:false,resolved:true,validRays:valid.length};
   const nearest=Math.sqrt(nearest2(p));return {depth:nearest<=boundaryGuard?0:nearest,inside:nearest>boundaryGuard,resolved:true,validRays:valid.length}
  }
  const distance=Math.sqrt(nearest2(p));
  if(distance<=boundaryGuard)return {depth:0,inside:false,resolved:true,reason:"boundary sample",validRays:valid.length};
  return {depth:null,inside:null,resolved:false,reason:"ray parity ambiguous",validRays:valid.length,distanceToSurface:distance};
 }
 return {depth,nearest2,bounds:root.b};
}
export {makeDepthSampler,triangleDistance2};