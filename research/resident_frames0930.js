/* Research frame residency planner. Never quantizes the requested pose:
 * resident native frames are optional; a missing exact bracket uses the
 * normal upload path. Explicit source angle array and payload limit. */
(function(root){
 'use strict';
 function check(A){if(!A||A.length<2)throw Error('native frame grid');for(let j=0;j<A.length;j++)if(!Number.isFinite(A[j])||(j&&A[j]<=A[j-1]))throw Error('native frame grid')}
 function bracket(A,e){if(!Number.isFinite(e)||e<A[0]||e>A[A.length-1])throw Error('angle outside grid');let lo=0,hi=A.length-1;while(hi-lo>1){let m=(hi+lo)>>1;if(A[m]<=e)lo=m;else hi=m}let t=(e-A[lo])/(A[hi]-A[lo]);return t===0?[lo,lo,0]:t===1?[hi,hi,0]:[lo,hi,t]}
 function plan(A,angles,stride,bytesPerComponent,budget){check(A);if(!Number.isSafeInteger(stride)||stride<1||![2,4].includes(bytesPerComponent)||!Number.isSafeInteger(budget)||budget<0)throw Error('budget');
  const idx=new Set(),capacity=Math.floor(budget/(stride*bytesPerComponent));
  for(const e of angles){if(e<A[0]||e>A[A.length-1])continue;const [a,b]=bracket(A,e);const need=[...new Set([a,b])].filter(i=>!idx.has(i));if(idx.size+need.length<=capacity)need.forEach(i=>idx.add(i))}
  const frames=Array.from(idx).sort((a,b)=>a-b),offsets=new Map(frames.map((i,j)=>[i,j*stride*bytesPerComponent]));return {frames,offsets,bytes:frames.length*stride*bytesPerComponent};
 }
 function pack(V,frames,stride){const out=new V.constructor(frames.length*stride);for(let j=0;j<frames.length;j++){const k=frames[j]*stride;if(k<0||k+stride>V.length)throw Error('frame index');out.set(V.subarray(k,k+stride),j*stride)}return out}
 const api={bracket,plan,pack};
 if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.NativeResidentFrames0930=api;
})(typeof globalThis!=='undefined'?globalThis:this);
