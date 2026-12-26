/* Research-only conservative time-coherent scalar-blend constraint builder.
 * A posed triangle's endpoints and proposed displacement field are affine in
 * time on each native interval. A caller supplies an independent upper bound
 * on the deviation of the real trajectory from that chord (including attached
 * vertices and output rounding). No SAT witness => explicit unresolved span.
 * Never interpret these rows as an anatomy, self, bone-contact, or device gate.
 */
(function(root,factory){
  const api=factory();
  if(typeof module==='object'&&module.exports)module.exports=api;
  else root.SweptBlendConstraints=api;
})(typeof globalThis==='object'?globalThis:this,function(){
'use strict';
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const neg=a=>a.map(x=>-x);
const lerp=(a,b,t)=>a.map((x,i)=>(1-t)*x+t*b[i]);
const at=(lo,hi,t)=>lo.map((v,i)=>lerp(v,hi[i],t));
const norm=a=>Math.hypot(...a);
const ZERO=[0,0,0];
const finiteTriangle=t=>Array.isArray(t)&&t.length===3&&t.every(v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite));
const validId=x=>x===null||typeof x==='string'&&x.length>0||Number.isSafeInteger(x)&&x>=0;
function checkedSide(s){
  if(!s||!finiteTriangle(s.start)||!finiteTriangle(s.end))throw new TypeError('invalid triangle endpoints');
  const d0=s.deltaStart??[ZERO,ZERO,ZERO],d1=s.deltaEnd??[ZERO,ZERO,ZERO],ids=s.ids??[null,null,null];
  if(!finiteTriangle(d0)||!finiteTriangle(d1)||!Array.isArray(ids)||ids.length!==3||!ids.every(validId))throw new TypeError('invalid correction field');
  for(let i=0;i<3;i++)if(ids[i]===null&&(norm(d0[i])!==0||norm(d1[i])!==0))throw new TypeError('fixed vertex has nonzero correction');
  const dev=s.deviationMm;
  if(!Number.isFinite(dev)||dev<0)throw new TypeError('invalid chord-deviation bound');
  return {start:s.start,end:s.end,deltaStart:d0,deltaEnd:d1,ids,deviationMm:dev};
}
function axesFrom(a,b,axes){
  const ea=a.map((v,i)=>sub(a[(i+1)%3],v)),eb=b.map((v,i)=>sub(b[(i+1)%3],v));
  const na=cross(ea[0],ea[1]),nb=cross(eb[0],eb[1]);
  axes.push(na,nb);
  for(const x of ea)for(const y of eb)axes.push(cross(x,y));
  // In-plane axes for coplanar and nearly coplanar faces. Any candidate
  // only certifies when its actual projection gap is strictly positive.
  for(const x of [...ea,...eb])axes.push(cross(na,x),cross(nb,x));
  for(const x of a)for(const y of b)axes.push(sub(y,x));
}
function gap(axis,a,b){
  // Use nine pair differences instead of subtracting separately large
  // projections, to reduce cancellation for far-origin anatomical meshes.
  let g=Infinity;
  for(const x of a)for(const y of b)g=Math.min(g,dot(axis,sub(y,x)));
  return g;
}
function chooseAxis(A,B,lo,hi){
  const a0=at(A.start,A.end,lo),a1=at(A.start,A.end,hi),b0=at(B.start,B.end,lo),b1=at(B.start,B.end,hi);
  const axes=[];
  axesFrom(a0,b0,axes);axesFrom(a1,b1,axes);
  axesFrom(at(A.start,A.end,(lo+hi)/2),at(B.start,B.end,(lo+hi)/2),axes);
  let best={gap:-Infinity,axis:null};
  for(const raw of axes){
    const n=norm(raw);if(!Number.isFinite(n)||n<1e-14)continue;
    const u=raw.map(x=>x/n);
    for(const axis of [u,neg(u)]){
      const g=Math.min(gap(axis,a0,b0),gap(axis,a1,b1));
      if(g>best.gap)best={gap:g,axis};
    }
  }
  return best;
}
function termsFor(idsA,idsB,i,j,x,y,axis){
  const m=new Map();
  const add=(id,val)=>{if(id!==null&&val!==0)m.set(id,(m.get(id)??0)+val)};
  add(idsA[i],dot(axis,x));add(idsB[j],-dot(axis,y));
  return [...m].filter(([,v])=>v!==0).map(([id,coefficient])=>({id,coefficient}));
}
function makeRows(A,B,t,axis,guard){
  const a=at(A.start,A.end,t),b=at(B.start,B.end,t);
  const da=at(A.deltaStart,A.deltaEnd,t),db=at(B.deltaStart,B.deltaEnd,t),rows=[];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++){
    const rhs=dot(axis,sub(b[j],a[i]))-guard;
    if(!Number.isFinite(rhs)||rhs<0)throw new Error('uncertain zero-blend feasibility');
    const terms=termsFor(A.ids,B.ids,i,j,da[i],db[j],axis);
    if(terms.some(x=>!Number.isFinite(x.coefficient)))throw new Error('nonfinite row coefficient');
    // Since every variable is independently bounded in [0,1], the maximum
    // LHS equals sum of positive coefficients. This safe pruning includes
    // a numerical reserve instead of rounding near-boundary rows away.
    const upper=terms.reduce((q,x)=>q+Math.max(0,x.coefficient),0);
    const safeRound=64*Number.EPSILON*Math.max(1,upper,Math.abs(rhs));
    if(upper+safeRound<=rhs||terms.length===0&&rhs>safeRound)continue;
    rows.push({terms,rhs,t,vertices:[i,j]});
  }
  return rows;
}
function build(input){
  if(!input||typeof input!=='object')throw new TypeError('missing input');
  const A=checkedSide(input.a),B=checkedSide(input.b);
  const depth=input.maxDepth??8,epsilon=input.epsilonMm??1e-6,num=input.numericReserveMm??1e-4,extra=input.extraMarginMm??0.002;
  if(!Number.isInteger(depth)||depth<0||depth>14||![epsilon,num,extra].every(Number.isFinite)||epsilon<=0||num<1e-8||extra<0)throw new TypeError('invalid guard settings');
  const coords=[...A.start,...A.end,...B.start,...B.end,...A.deltaStart,...A.deltaEnd,...B.deltaStart,...B.deltaEnd].flat();
  const magnitude=Math.max(1,...coords.map(Math.abs));
  // Parent/candidate real trajectory is within the caller's chord bounds.
  const guard=epsilon+A.deviationMm+B.deviationMm+Math.max(num,128*Number.EPSILON*magnitude);
  if(!Number.isFinite(guard))throw new TypeError('nonfinite guard');
  const certificates=[],unresolved=[],rows=[];
  function walk(lo,hi,d){
    const cert=chooseAxis(A,B,lo,hi);
    if(cert.axis&&cert.gap>guard){
      // Keep a positive margin while zero-blend remains strictly feasible.
      const margin=guard+Math.min(extra,(cert.gap-guard)*0.5);
      try{
        const rr=[...makeRows(A,B,lo,cert.axis,margin),...makeRows(A,B,hi,cert.axis,margin)];
        certificates.push({lo,hi,axis:cert.axis,parentGap:cert.gap,guard:margin,firstRow:rows.length,rowCount:rr.length});
        rows.push(...rr);
        return;
      }catch(e){
        if(!(e instanceof Error))throw e;
        // A numerically uncertain row is never marked certified.
      }
    }
    if(d===depth){unresolved.push({lo,hi,parentGap:Number.isFinite(cert.gap)?cert.gap:null});return}
    const mid=(lo+hi)/2;walk(lo,mid,d+1);walk(mid,hi,d+1);
  }
  walk(0,1,0);
  const variables=[...new Set([...A.ids,...B.ids].filter(x=>x!==null))];
  return {complete:unresolved.length===0,guardMm:guard,variables,variableBounds:[0,1],certificates,unresolved,rows};
}
function checkRows(system,weights,{tolerance=0}={}){
  if(!system||!Array.isArray(system.rows)||!Array.isArray(system.variables)||!(weights instanceof Map)||!Number.isFinite(tolerance)||tolerance<0)throw new TypeError('invalid check arguments');
  for(const id of system.variables)if(!weights.has(id)||!Number.isFinite(weights.get(id))||weights.get(id)<0||weights.get(id)>1)throw new TypeError('missing or out-of-bound weight');
  const violations=[];
  for(let i=0;i<system.rows.length;i++){
    const r=system.rows[i],lhs=r.terms.reduce((s,t)=>s+t.coefficient*weights.get(t.id),0);
    if(!Number.isFinite(lhs)||lhs>r.rhs+tolerance)violations.push({row:i,lhs,rhs:r.rhs});
  }
  // Positive numerical tolerance is a solver diagnostic only, not a proof.
  return {rowsSatisfied:violations.length===0,allCertified:system.complete&&violations.length===0&&tolerance===0,violations};
}
/* A conservative broad phase for all possible [0,1] blend values.
 * Each coordinate is bilinear in time and scalar blend. Its extremes on the
 * rectangle occur at corners, even if vertices share blend variables.
 * Expand each by a caller-certified Euclidean deviation bound and numerical
 * reserve. A disjoint pair of boxes proves separation for every assignment.
 */
function sweptBounds(side,{numericReserveMm=1e-4}={}){
  const S=checkedSide(side);
  if(!Number.isFinite(numericReserveMm)||numericReserveMm<1e-8)throw new TypeError('invalid reserve');
  const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(let i=0;i<3;i++)for(let k=0;k<3;k++){
    const corners=[S.start[i][k],S.end[i][k],S.start[i][k]+S.deltaStart[i][k],S.end[i][k]+S.deltaEnd[i][k]];
    if(!corners.every(Number.isFinite))throw new TypeError('nonfinite swept box');
    lo[k]=Math.min(lo[k],...corners);hi[k]=Math.max(hi[k],...corners);
  }
  const mag=Math.max(1,...lo.map(Math.abs),...hi.map(Math.abs));
  const pad=S.deviationMm+Math.max(numericReserveMm,128*Number.EPSILON*mag);
  const lower=lo.map(x=>x-pad),upper=hi.map(x=>x+pad);
  if(!lower.every(Number.isFinite)||!upper.every(Number.isFinite))throw new TypeError('nonfinite expanded swept box');
  return {lower,upper};
}
function boxesSeparated(a,b,{epsilonMm=1e-6}={}){
  if(!Number.isFinite(epsilonMm)||epsilonMm<=0)throw new TypeError('invalid epsilon');
  for(const x of [a,b])if(!x||!Array.isArray(x.lower)||!Array.isArray(x.upper)||x.lower.length!==3||x.upper.length!==3||!x.lower.every(Number.isFinite)||!x.upper.every(Number.isFinite)||x.lower.some((v,i)=>v>x.upper[i]))throw new TypeError('invalid swept box');
  return a.lower.some((x,i)=>x-b.upper[i]>epsilonMm||b.lower[i]-a.upper[i]>epsilonMm);
}
function buildBatch(pairs,options={}){
  if(!Array.isArray(pairs))throw new TypeError('invalid pair list');
  const rows=[],variables=new Set(),records=[],seen=new Set(),unresolvedPairs=[];
  for(const p of pairs){
    if(!p||!validId(p.id)||p.id===null||seen.has(p.id))throw new TypeError('duplicate or invalid pair id');
    seen.add(p.id);
    const a=checkedSide(p.a),b=checkedSide(p.b);
    for(const id of [...a.ids,...b.ids])if(id!==null)variables.add(id);
    const base={id:p.id,firstRow:rows.length};
    if(boxesSeparated(sweptBounds(a,options),sweptBounds(b,options),options)){
      records.push({...base,broadPhaseSafe:true,complete:true,rowCount:0,certificates:[],unresolved:[]});
      continue;
    }
    const r=build({...options,a,b});
    rows.push(...r.rows.map(row=>({...row,pairId:p.id})));
    records.push({...base,broadPhaseSafe:false,complete:r.complete,rowCount:r.rows.length,certificates:r.certificates.map(c=>({...c,firstRow:c.firstRow+base.firstRow})),unresolved:r.unresolved,guardMm:r.guardMm});
    if(!r.complete)unresolvedPairs.push(p.id);
  }
  return {complete:unresolvedPairs.length===0,variableBounds:[0,1],variables:[...variables],rows,records,unresolvedPairs};
}
/* Cheap conservative fallback for the special case where all free variables
 * share one scalar across all native intervals. This is not an optimizer:
 * a multi-variable LP may permit more displacement. Use this to identify
 * the limiting interval before paying for a large joint solve. */
function uniformSafeScale(system){
  if(!system||!Array.isArray(system.rows)||!Array.isArray(system.variables))throw new TypeError('invalid system');
  if(!system.complete)return {certified:false,scale:null,reason:'unresolved parent spans'};
  let bound=1,limitingRow=null;
  for(let i=0;i<system.rows.length;i++){
    const row=system.rows[i],s=row.terms.reduce((v,t)=>v+t.coefficient,0);
    if(!Number.isFinite(s)||!Number.isFinite(row.rhs)||row.rhs<0)return {certified:false,scale:null,reason:'invalid zero-blend feasibility'};
    if(s>0&&row.rhs/s<bound){bound=row.rhs/s;limitingRow=i}
  }
  let scale=Math.max(0,Math.min(1,bound));
  const at=x=>checkRows(system,new Map(system.variables.map(id=>[id,x])));
  if(!at(scale).allCertified){
    let lo=0,hi=scale;if(!at(lo).allCertified)return {certified:false,scale:null,reason:'zero blend not certified'};
    for(let i=0;i<54;i++){const mid=(lo+hi)/2;if(at(mid).allCertified)lo=mid;else hi=mid}
    scale=lo;
  }
  return {certified:at(scale).allCertified,scale,limitingRow,limitingPair:limitingRow===null?null:system.rows[limitingRow].pairId??null};
}
return {build,checkRows,sweptBounds,boxesSeparated,buildBatch,uniformSafeScale};
});