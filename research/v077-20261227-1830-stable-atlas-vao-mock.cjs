/* Isolated mock-only renderer state regression. Run from repo root with Node.
   Does not certify GPU output, frame speed, or physical devices. */
const fs=require("fs"),assert=require("assert");
const src=fs.readFileSync("engine/renderer.js","utf8"),mod=fs.readFileSync("research/v077-20261227-1830-stable-atlas-vao-renderer-experiment.js","utf8");
function setup(code,mode){
 const root={MuscleGPU:{vertexShader:()=>""}};new Function("globalThis",code)(root);
 let current=null,arr=null,n=0;const def={attrs:{},element:null},draws=[],stats={binds:0,attribs:0,createVAO:0,deleteVAO:0,draws:0};const vao=()=>current||def;
 const gl={ARRAY_BUFFER:1,ELEMENT_ARRAY_BUFFER:2,STATIC_DRAW:3,FLOAT:4,TRIANGLES:5,UNSIGNED_SHORT:6,VERTEX_SHADER:7,FRAGMENT_SHADER:8,COMPILE_STATUS:9,LINK_STATUS:10,createShader:()=>({}),shaderSource(){},compileShader(){},getShaderParameter:()=>true,createProgram:()=>({}),attachShader(){},linkProgram(){},deleteShader(){},getProgramParameter:()=>true,getAttribLocation:(p,k)=>["pos","normal","weight","lane","materialT","originBlend"].indexOf(k),getUniformLocation:(p,k)=>k,createBuffer:()=>"buffer:"+(++n),bindBuffer:(t,b)=>{stats.binds++;if(t===1)arr=b;else vao().element=b},bufferData(){},enableVertexAttribArray(){},vertexAttribPointer:(a,size,type,norm,stride,offs)=>{stats.attribs++;vao().attrs[a]=[arr,size,type,norm,stride,offs]},useProgram(){},uniformMatrix4fv(){},uniform1f(){},uniform2fv(){},uniform3fv(){},uniform4fv(){},deleteBuffer(){},drawElements:(...x)=>{stats.draws++;draws.push({attrs:JSON.parse(JSON.stringify(vao().attrs)),element:vao().element,args:x})}};
 const mk=()=>{stats.createVAO++;return mode==="allocation-failure"?null:{attrs:{},element:null}},bind=v=>current=v,del=v=>{stats.deleteVAO++};
 if(mode==="native"||mode==="allocation-failure")Object.assign(gl,{createVertexArray:mk,bindVertexArray:bind,deleteVertexArray:del});
 if(mode==="extension")gl.getExtension=()=>({createVertexArrayOES:mk,bindVertexArrayOES:bind,deleteVertexArrayOES:del});
 if(mode==="unavailable")gl.getExtension=()=>null;
 return {r:new root.MuscleRenderer(gl,"",()=>{}),gl,stats,draws,get current(){return current}};
}
const B={weights:new Float32Array([0,.5,1]),lane:new Float32Array([0,1,2]),material:new Float32Array([0,.5,1]),blendRange:[0,1],field:{controls:[[]]},definition:{tissues:{tendonStart:.8}},reference:[1,0,0]};
const state={binding:B,restFlat:new Float32Array(12),nowFlat:new Float32Array(12),a:{q:[0,0,0,1]},b:{q:[0,0,0,1]},contact:null};
const g={vbo:"pos-a",nbo:"nor-a",ibo:"idx-a",count:3},mats={mvp:new Float32Array(16),model:new Float32Array(16),anchorA:new Float32Array(16),anchorB:new Float32Array(16)};
function run(code,mode,on){
 const x=setup(code,mode);x.r.stableVAO=on;
 const draw=geom=>{assert(x.r.draw(state,geom,mats,[1,0,0]));assert.equal(x.current,null)};
 draw(g);draw(g);draw({...g});draw({...g,nbo:"nor-b"});draw({...g,nbo:"nor-b"});
 assert.equal(x.r.draw({...state,liftSingular:true},g,mats,[1,0,0]),false);
 return {draws:x.draws,stats:x.stats,vaoStats:x.r.vaoStats??null};
}
const base=run(src,"native",false),rows=[];
for(const mode of ["native","extension","unavailable","allocation-failure"]){
 const a=run(mod,mode,true);assert.deepStrictEqual(a.draws,base.draws);rows.push({mode,stats:a.stats,vaoStats:a.vaoStats,identicalDraws:true});
}
const x=setup(mod,"native");x.r.stableVAO=true;
x.gl.drawElements=()=>{throw Error("forced draw failure")};assert.throws(()=>x.r.draw(state,g,mats,[1,0,0]));assert.equal(x.current,null);
console.log(JSON.stringify({baseline:base.stats,rows,failureRestoresDefault:true},null,2));
