/**
 * Research-only triangle traversal order for an opaque, rigid render mesh.
 * The source face array, vertex positions, normals and triangle winding are
 * not modified. Never use the reordered array as an anatomy/collision index.
 */
export function reorderRigidRenderFaces(faces, vertexCount, cacheSize=32){
 if(!Number.isInteger(vertexCount)||vertexCount<0||!Number.isInteger(cacheSize)||cacheSize<3||cacheSize>128||faces.length%3)throw Error('invalid index input');
 const tCount=faces.length/3,degree=new Uint32Array(vertexCount);
 for(const v of faces){if(!Number.isInteger(v)||v<0||v>=vertexCount)throw Error('invalid vertex index');degree[v]++;}
 const offsets=new Uint32Array(vertexCount+1);for(let i=0;i<vertexCount;i++)offsets[i+1]=offsets[i]+degree[i];
 const cursor=offsets.slice(),incident=new Uint32Array(faces.length);
 for(let i=0;i<faces.length;i++)incident[cursor[faces[i]]++]=Math.floor(i/3);
 const used=new Uint8Array(tCount),stamp=new Uint32Array(tCount),where=new Int16Array(vertexCount).fill(-1);
 const cache=[],out=new Uint32Array(faces.length);let fallback=0,epoch=0;
 for(let n=0;n<tCount;n++){
  let best=-1,bs=-Infinity;epoch++;
  for(let j=0;j<cache.length;j++){
   const v=cache[j];
   for(let k=offsets[v];k<offsets[v+1];k++){
    const t=incident[k];if(used[t]||stamp[t]===epoch)continue;stamp[t]=epoch;
    let score=0;for(let l=0;l<3;l++){const u=faces[3*t+l],p=where[u];score+=(p>=0?10000+(cacheSize-p)*10:0)-Math.min(degree[u],100);}
    if(score>bs||(score===bs&&t<best)){best=t;bs=score;}
   }
  }
  if(best<0){while(fallback<tCount&&used[fallback])fallback++;best=fallback;}
  if(best<0||best>=tCount||used[best])throw Error('triangle order lost');
  used[best]=1;
  for(let l=0;l<3;l++){
   const v=faces[3*best+l];out[3*n+l]=v;degree[v]--;
   const p=cache.indexOf(v);if(p>=0)cache.splice(p,1);cache.unshift(v);
   if(cache.length>cacheSize){where[cache.pop()]=-1;}
  }
  for(let j=0;j<cache.length;j++)where[cache[j]]=j;
 }
 return Array.from(out);
}
export function cacheMissCount(faces,capacity,policy='lru'){
 const c=[];let miss=0;
 for(const v of faces){const i=c.indexOf(v);if(i<0){miss++;c.unshift(v);if(c.length>capacity)c.pop();}else if(policy==='lru'){c.splice(i,1);c.unshift(v);}}
 return miss;
}
