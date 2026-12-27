/**
 * Research-only exact raw-to-stock grid mapping. Recreates the normal
 * v58Parse incremental average in source face-corner order (not a nearest
 * point guess). Before weight transfer, old grid positions must match the
 * Float32 stock rest coordinates exactly. Candidate raw source vertices
 * must equal a raw input corner exactly. Preserves old owner/weight,
 * never assigns a new attachment site.
 */
function reproduceStockGrid({rawWorldCorners,gridWorld}){
 if(!ArrayBuffer.isView(rawWorldCorners)&&!Array.isArray(rawWorldCorners))throw Error("invalid raw corners");
 if(!Number.isFinite(gridWorld)||gridWorld<=0||rawWorldCorners.length%3||!rawWorldCorners.length)throw Error("invalid grid");
 const map=new Map(),rawMap=new Map(),vertices=[],counts=[],cornerOwner=new Uint32Array(rawWorldCorners.length/3);
 for(let i=0;i<rawWorldCorners.length/3;i++){
  const p=[rawWorldCorners[i*3],rawWorldCorners[i*3+1],rawWorldCorners[i*3+2]];if(!p.every(Number.isFinite))throw Error("nonfinite corner");
  const key=p.map(x=>Math.round(x/gridWorld)).join(","),rkey=p.join(",");
  let j=map.get(key);
  if(j===undefined){j=vertices.length/3;map.set(key,j);vertices.push(...p);counts.push(1)}
  else {const c=++counts[j];for(let k=0;k<3;k++)vertices[3*j+k]+=(p[k]-vertices[3*j+k])/c}
  cornerOwner[i]=j;
  if(rawMap.has(rkey)&&rawMap.get(rkey)!==j)throw Error("inconsistent raw identity");rawMap.set(rkey,j)
 }
 return {vertices:Float32Array.from(vertices),counts,cornerOwner,rawMap};
}
function transferExactGridWeights({rawWorldCorners,gridWorld,stockRest,stockWeights,candidateRawPositions}){
 const g=reproduceStockGrid({rawWorldCorners,gridWorld});
 if(stockRest.length!==g.vertices.length||stockWeights.length!==g.vertices.length/3||candidateRawPositions.length%3||!candidateRawPositions.length)throw Error("dimension mismatch");
 for(let i=0;i<stockRest.length;i++)if(!Number.isFinite(stockRest[i])||Math.fround(stockRest[i])!==g.vertices[i])throw Error("stock grid rest mismatch");
 const w=Float32Array.from(stockWeights);for(let i=0;i<w.length;i++)if(!Number.isFinite(w[i])||w[i]<0||w[i]>1||w[i]!==Number(stockWeights[i]))throw Error("stock weights not exact Float32 in range");
 const owner=new Uint32Array(candidateRawPositions.length/3),weights=new Float32Array(owner.length);let origin=0,insertion=0;
 for(let i=0;i<owner.length;i++){const p=[candidateRawPositions[i*3],candidateRawPositions[i*3+1],candidateRawPositions[i*3+2]];if(!p.every(Number.isFinite))throw Error("nonfinite candidate");const j=g.rawMap.get(p.join(","));if(j===undefined)throw Error("candidate not exact raw source corner");owner[i]=j;weights[i]=w[j];if(weights[i]===0)origin++;else if(weights[i]===1)insertion++}
 return {owner,weights,origin,insertion,free:weights.length-origin-insertion,stockRestExact:true,sourceOwnersInherited:true,releaseReady:false};
}
export {reproduceStockGrid,transferExactGridWeights};
