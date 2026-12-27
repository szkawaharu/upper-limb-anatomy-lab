/** Research only: reproduce original CPU mesh normal arithmetic with
 * flat numeric buffers, preserve vertex/face/index identity, reuse GL
 * allocations. No anatomical model changes. */
function flatNormals(P,F){
 if(!(P instanceof Float32Array)||P.length%3||F.length%3)throw Error("invalid flat mesh");
 const n=P.length/3,A=new Float64Array(P.length);
 for(let f=0;f<F.length;f+=3){
  const i=F[f],j=F[f+1],k=F[f+2];if(i<0||j<0||k<0||i>=n||j>=n||k>=n||!Number.isInteger(i)||!Number.isInteger(j)||!Number.isInteger(k))throw Error("invalid topology");
  const a=3*i,b=3*j,c=3*k,x=P[b]-P[a],y=P[b+1]-P[a+1],z=P[b+2]-P[a+2],u=P[c]-P[a],v=P[c+1]-P[a+1],w=P[c+2]-P[a+2];
  const X=y*w-z*v,Y=z*u-x*w,Z=x*v-y*u;
  A[a]+=X;A[a+1]+=Y;A[a+2]+=Z;A[b]+=X;A[b+1]+=Y;A[b+2]+=Z;A[c]+=X;A[c+1]+=Y;A[c+2]+=Z;
 }
 const N=new Float32Array(P.length);for(let a=0;a<A.length;a+=3){const l=Math.hypot(A[a],A[a+1],A[a+2])||1,m=1/l;N[a]=A[a]*m;N[a+1]=A[a+1]*m;N[a+2]=A[a+2]*m}
 return N;
}
function bounds(P){const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(let i=0;i<P.length;i++){const k=i%3,x=P[i];if(!Number.isFinite(x))throw Error("nonfinite vertex");lo[k]=Math.min(lo[k],x);hi[k]=Math.max(hi[k],x)}return [lo,hi]}
function makeGeometry(gl,P,F){
 const N=flatNormals(P,F),long=P.length/3>65535,indexType=long?gl.UNSIGNED_INT:gl.UNSIGNED_SHORT;
 if(long&&!gl.getExtension("OES_element_index_uint"))throw Error("32-bit indices unavailable");
 const I=long?Uint32Array.from(F):Uint16Array.from(F),g={vbo:gl.createBuffer(),nbo:gl.createBuffer(),ibo:gl.createBuffer(),count:I.length,indexType,box:bounds(P),vertices:P.length,faces:I,lastNormals:N};
 if(!g.vbo||!g.nbo||!g.ibo)throw Error("GL allocation");
 gl.bindBuffer(gl.ARRAY_BUFFER,g.vbo);gl.bufferData(gl.ARRAY_BUFFER,P,gl.DYNAMIC_DRAW);
 gl.bindBuffer(gl.ARRAY_BUFFER,g.nbo);gl.bufferData(gl.ARRAY_BUFFER,N,gl.DYNAMIC_DRAW);
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,g.ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,I,gl.STATIC_DRAW);
 return g;
}
function updateGeometry(gl,g,P,F){
 if(P.length!==g.vertices||F.length!==g.faces.length)throw Error("geometry dimensions changed");
 for(let i=0;i<F.length;i++)if(F[i]!==g.faces[i])throw Error("topology changed");
 const N=flatNormals(P,F);g.box=bounds(P);g.lastNormals=N;
 gl.bindBuffer(gl.ARRAY_BUFFER,g.vbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,P);
 gl.bindBuffer(gl.ARRAY_BUFFER,g.nbo);gl.bufferSubData(gl.ARRAY_BUFFER,0,N);
 return g;
}
function disposeGeometry(gl,g){for(const k of ["vbo","nbo","ibo"])gl.deleteBuffer(g[k])}
export {flatNormals,bounds,makeGeometry,updateGeometry,disposeGeometry};
