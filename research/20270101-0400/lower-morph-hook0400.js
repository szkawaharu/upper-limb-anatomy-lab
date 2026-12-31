// Research-only independent GPU lower trapezius morph on common exact source LOD.
// Uses dedicated 7-attribute program, no new attributes in ordinary shader.
// This is a display proof, not a full motion contact certificate or production switch.
let morph0400Mode='stock',morph0400Manifest=null,morph0400Program=null,morph0400Attr={},morph0400Uni={},morph0400Endpoints=new Map(),morph0400Intervals=new Map(),morph0400F=null,morph0400Ibo=null,morph0400Cpu=null,morph0400Draws=[],morph0400Stats={uploads:0,bytes:0,cpuUpdates:0,gpuDraws:0,cpuDraws:0,computeMs:0,submitMs:0};
const morph0400Orig=v73DrawMuscle;
function morph0400Guard(){const p=v56ReadPose();return morph0400Manifest&&['cpu','gpu'].includes(morph0400Mode)&&p.elev>=0&&p.elev<=171&&v56Side==='right'&&!v56DrawMirror&&p.plane===90&&settings.sync&&!Object.entries(p).some(([k,v])=>!['elev','plane'].includes(k)&&(typeof v==='boolean'?v:Number(v)!==0))}
function morph0400Choose(a){const angles=morph0400Manifest.angles;let i=angles.findIndex((x,j)=>j>0&&a<=x);if(i<0)i=angles.length-1;const a0=angles[i-1],a1=angles[i],t=(a-a0)/(a1-a0);if(!(t>=0&&t<=1))throw Error('morph outside source interval');return {a0,a1,t,A:morph0400Endpoints.get(a0),B:morph0400Endpoints.get(a1),N:morph0400Intervals.get(a0+'/'+a1)}}
function morph0400Buffer(data,usage=gl.STATIC_DRAW){const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,data,usage);morph0400Stats.uploads++;morph0400Stats.bytes+=data.byteLength;return b}
function morph0400CpuAt(a,c){
 const t=performance.now(),z=morph0400Cpu,aa=c.A.hi,al=c.A.lo,bb=c.B.hi,bl=c.B.lo;
 for(let i=0;i<z.dec.length;i++){const x=aa[i]+al[i],y=bb[i]+bl[i],v=x+(y-x)*c.t;z.dec[i]=v;z.hi[i]=v;z.lo[i]=v-z.hi[i]}
 qa1430Raw=z.raw;qa1430Normals=z.normal;qa1430TypedNormal(z.dec,morph0400F);morph0400Stats.computeMs+=performance.now()-t;
 const t1=performance.now();for(const [b,x]of [[z.hb,z.hi],[z.lb,z.lo],[z.nb,z.normal]]){gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferSubData(gl.ARRAY_BUFFER,0,x);morph0400Stats.uploads++;morph0400Stats.bytes+=x.byteLength}
 morph0400Stats.submitMs+=performance.now()-t1;morph0400Stats.cpuUpdates++;z.angle=a;
}
function morph0400Draw(spec){
 const p=v56ReadPose(),c=morph0400Choose(p.elev);let buffers,tt=c.t;
 if(morph0400Mode==='cpu'){const z=morph0400Cpu;if(z.angle!==p.elev)morph0400CpuAt(p.elev,c);buffers=[z.hb,z.lb,z.hb,z.lb,z.nb,z.zero,z.zero];tt=0;morph0400Stats.cpuDraws++}else{buffers=[c.A.hb,c.A.lb,c.B.hb,c.B.lb,...c.N.buffers];morph0400Stats.gpuDraws++}
 const old=gl.getParameter(gl.CURRENT_PROGRAM);gl.useProgram(morph0400Program);gl.uniformMatrix4fv(morph0400Uni.pv,false,new Float32Array(pv));gl.uniform1f(morph0400Uni.t,tt);gl.uniform3fv(morph0400Uni.color,highlightColor(spec.id,[.67,.26,.30]));gl.uniform1f(morph0400Uni.opacity,1);gl.uniform1f(morph0400Uni.kind,1);
 for(const [i,k]of ['p0','l0','p1','l1','n0','n1','n2'].entries()){const a=morph0400Attr[k];gl.bindBuffer(gl.ARRAY_BUFFER,buffers[i]);gl.enableVertexAttribArray(a);gl.vertexAttribPointer(a,3,gl.FLOAT,false,0,0)}
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,morph0400Ibo);gl.drawElements(gl.TRIANGLES,morph0400F.length,gl.UNSIGNED_INT,0);
 for(const a of Object.values(morph0400Attr))gl.disableVertexAttribArray(a);gl.useProgram(old);
 morph0400Draws.push({mode:morph0400Mode,elev:p.elev,interval:[c.a0,c.a1],t:c.t,faces:morph0400F.length/3});
}
v73DrawMuscle=function(spec,m){if(spec.id==='v59TrapLower'&&morph0400Guard()){morph0400Draw(spec);return true}return morph0400Orig(spec,m)};
window.__qaMorph0400={
 async load(){
  if(SOFTWARE||!gl.getExtension('OES_element_index_uint')||gl.getParameter(gl.MAX_VERTEX_ATTRIBS)<7)throw Error('required WebGL1 morph capability missing');
  const manifest=await(await fetch('/payload/manifest.json')).json();morph0400Manifest=manifest;const read=async(r,T)=>{let a=new T(await(await fetch('/payload/'+r.file)).arrayBuffer());if(await sha1730(a)!==r.sha256)throw Error('payload hash '+r.file);return a};
  const vs=`precision highp float;attribute vec3 p0;attribute vec3 l0;attribute vec3 p1;attribute vec3 l1;attribute vec3 n0;attribute vec3 n1;attribute vec3 n2;uniform mat4 pv;uniform float t;varying vec3 N;varying vec3 W;void main(){vec3 h=mix(p0,p1,t);vec3 l=mix(l0,l1,t);vec3 q=n0+t*(n1+t*n2);N=normalize(q);W=h+l;gl_Position=pv*vec4(h,1.)+pv*vec4(l,0.);}`;
  morph0400Program=gl.createProgram();gl.attachShader(morph0400Program,shader(gl.VERTEX_SHADER,vs));gl.attachShader(morph0400Program,shader(gl.FRAGMENT_SHADER,shaderFS));gl.linkProgram(morph0400Program);if(!gl.getProgramParameter(morph0400Program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(morph0400Program));
  for(const k of ['p0','l0','p1','l1','n0','n1','n2']){const a=gl.getAttribLocation(morph0400Program,k);if(a<0)throw Error('missing morph attrib '+k);morph0400Attr[k]=a}
  for(const k of ['pv','t','color','opacity','kind'])morph0400Uni[k]=gl.getUniformLocation(morph0400Program,k);
  const uploaded=[],old=gl.bufferData;gl.bufferData=function(target,data,...rest){if(ArrayBuffer.isView(data))uploaded.push({target,bytes:data.byteLength,promise:sha1730(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice())});return old.call(this,target,data,...rest)};
  const expected=[];
  try{
   morph0400F=await read(manifest.indices,Uint32Array);morph0400Ibo=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,morph0400Ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,morph0400F,gl.STATIC_DRAW);expected.push(manifest.indices.sha256);
   for(const r of manifest.endpoints){const hi=await read(r.high,Float32Array),lo=await read(r.low,Float32Array);if(hi.length!==manifest.vertices*3||lo.length!==hi.length)throw Error('endpoint size');const z=new Float64Array(hi.length);for(let i=0;i<z.length;i++)z[i]=hi[i]+lo[i];if(await sha1730(z)!==r.decodedSHA)throw Error('endpoint decode');morph0400Endpoints.set(r.angle,{hi,lo,hb:morph0400Buffer(hi),lb:morph0400Buffer(lo)});expected.push(r.high.sha256,r.low.sha256)}
   for(const r of manifest.intervals){const C=[];for(const d of r.coefficients){const x=await read(d,Float32Array);if(x.length!==manifest.vertices*3)throw Error('normal coefficient size');C.push(morph0400Buffer(x));expected.push(d.sha256)}morph0400Intervals.set(r.angles.join('/'),{buffers:C})}
  }finally{gl.bufferData=old}
  const actual=await Promise.all(uploaded.map(x=>x.promise));if(actual.length!==expected.length||actual.some((x,i)=>x!==expected[i]))throw Error('actual static GPU upload identity');
  const N=manifest.vertices*3,hi=new Float32Array(N),lo=new Float32Array(N),normal=new Float32Array(N);morph0400Cpu={hi,lo,normal,dec:new Float64Array(N),raw:new Float64Array(N),hb:morph0400Buffer(hi,gl.DYNAMIC_DRAW),lb:morph0400Buffer(lo,gl.DYNAMIC_DRAW),nb:morph0400Buffer(normal,gl.DYNAMIC_DRAW),zero:morph0400Buffer(new Float32Array(N)),angle:NaN};
  gl.finish();if(gl.getError())throw Error('morph initialization GL error');
  return {vertices:manifest.vertices,faces:manifest.faces,actualStaticBufferHashes:actual,expectedStaticBufferHashes:expected,maxVertexAttribs:gl.getParameter(gl.MAX_VERTEX_ATTRIBS),shaderPrecision:gl.getShaderPrecisionFormat(gl.VERTEX_SHADER,gl.HIGH_FLOAT).precision,initialStats:{...morph0400Stats}};
 },
 reset(){morph0400Stats={uploads:0,bytes:0,cpuUpdates:0,gpuDraws:0,cpuDraws:0,computeMs:0,submitMs:0};morph0400Draws=[];if(morph0400Cpu)morph0400Cpu.angle=NaN},
 async frame(a,yaw,mode,close){
  morph0400Mode='stock';__qa2330.setup(a,'oblique');state.yaw=yaw*Math.PI/180;if(close){state.pitch=close.pitch;state.target=close.target.slice();state.zoom=close.zoom}
  morph0400Mode=mode;this.reset();const pending=__qa2330.capture();const r=await pending;r.mode=mode;r.angle=a;r.yaw=yaw;r.draws=morph0400Draws.slice();r.guard=morph0400Guard();r.stats={...morph0400Stats};if(gl.getError())throw Error('morph draw error');return r;
 },
 async motion(angles,mode,close){
  morph0400Mode='stock';__qa2330.setup(angles[0],'oblique');if(close){state.pitch=close.pitch;state.target=close.target.slice();state.zoom=close.zoom}morph0400Mode=mode;this.reset();const rows=[];v572Moving=true;
  for(const a of angles){const t=performance.now();$('elev').value=String(a);update();render();const submitMs=performance.now()-t;gl.finish();rows.push({requested:a,actual:v56ReadPose().elev,bones:qa2230Bones(),submitMs,finishMs:performance.now()-t,guard:morph0400Guard()});if(gl.getError())throw Error('motion GL error')}
  v572Moving=false;const out={mode,rows,stats:{...morph0400Stats},draws:morph0400Draws.slice()};morph0400Mode='stock';return out;
 }
};
