import {webkit} from "playwright";
import assert from "node:assert/strict";
const b=await webkit.launch({headless:true,executablePath:process.env.CHROME_PATH||webkit.executablePath()});
try{
 const p=await b.newPage({viewport:{width:390,height:844},deviceScaleFactor:3,isMobile:true,hasTouch:true});
 const result=await p.evaluate(()=>{
  const c1=document.createElement("canvas");const g1=c1.getContext("webgl",{antialias:true,alpha:false});
  const caps={webgl1:!!g1,depthTexture:!!g1?.getExtension("WEBGL_depth_texture"),fragDepth:!!g1?.getExtension("EXT_frag_depth"),webgl1Antialias:g1?.getContextAttributes().antialias??null};
  const c=document.createElement("canvas");c.width=256;c.height=256;const g=c.getContext("webgl2",{antialias:true,alpha:false,preserveDrawingBuffer:false});caps.webgl2=!!g;
  if(!g)return {caps,available:false,reason:"WebGL2 unavailable",releaseReady:false};
  const S=256,rows=[];
  caps.maxSamples=g.getParameter(g.MAX_SAMPLES);caps.colorSamples=g.getInternalformatParameter(g.RENDERBUFFER,g.RGBA8,g.SAMPLES);caps.depthSamples=g.getInternalformatParameter(g.RENDERBUFFER,g.DEPTH_COMPONENT16,g.SAMPLES);
  const compile=(kind,src)=>{const sh=g.createShader(kind);g.shaderSource(sh,src);g.compileShader(sh);if(!g.getShaderParameter(sh,g.COMPILE_STATUS))throw Error(g.getShaderInfoLog(sh));return sh};
  const prog=g.createProgram();g.attachShader(prog,compile(g.VERTEX_SHADER,"#version 300 es\nin vec3 p;void main(){gl_Position=vec4(p,1.0);}"));g.attachShader(prog,compile(g.FRAGMENT_SHADER,"#version 300 es\nprecision highp float;uniform vec3 col;out vec4 o;void main(){o=vec4(col,1.);}"));g.linkProgram(prog);if(!g.getProgramParameter(prog,g.LINK_STATUS))throw Error(g.getProgramInfoLog(prog));g.useProgram(prog);
  const pos=g.getAttribLocation(prog,"p"),col=g.getUniformLocation(prog,"col"),buf=g.createBuffer();g.bindBuffer(g.ARRAY_BUFFER,buf);g.enableVertexAttribArray(pos);g.vertexAttribPointer(pos,3,g.FLOAT,false,0,0);
  function fb(samples){
   const f=g.createFramebuffer();g.bindFramebuffer(g.FRAMEBUFFER,f);
   const col=g.createRenderbuffer(),depth=g.createRenderbuffer();
   for(const [obj,fmt,attach]of [[col,g.RGBA8,g.COLOR_ATTACHMENT0],[depth,g.DEPTH_COMPONENT16,g.DEPTH_ATTACHMENT]]){g.bindRenderbuffer(g.RENDERBUFFER,obj);if(samples)g.renderbufferStorageMultisample(g.RENDERBUFFER,samples,fmt,S,S);else g.renderbufferStorage(g.RENDERBUFFER,fmt,S,S);g.framebufferRenderbuffer(g.FRAMEBUFFER,attach,g.RENDERBUFFER,obj)}
   const status=g.checkFramebufferStatus(g.FRAMEBUFFER);if(status!==g.FRAMEBUFFER_COMPLETE)throw Error("incomplete framebuffer "+status);return {f,col,depth,samples};
  }
  function bind(f){g.bindFramebuffer(g.FRAMEBUFFER,f.f);g.viewport(0,0,S,S);g.enable(g.DEPTH_TEST);g.depthFunc(g.LESS);g.disable(g.CULL_FACE);g.disable(g.BLEND);g.depthMask(true)}
  function clear(){g.clearColor(.053,.091,.145,1);g.clearDepth(1);g.clear(g.COLOR_BUFFER_BIT|g.DEPTH_BUFFER_BIT)}
  function tri(v,color){g.bindBuffer(g.ARRAY_BUFFER,buf);g.bufferData(g.ARRAY_BUFFER,new Float32Array(v),g.STREAM_DRAW);g.uniform3fv(col,color);g.drawArrays(g.TRIANGLES,0,3)}
  function staticBody(){tri([-.91,-.76,.2,.78,-.81,.2,.14,.95,.2],[.83,.74,.59]);tri([-.65,.82,-.35,.74,.27,-.35,-.90,-.18,-.35],[.38,.73,.62]);tri([-.12,-.87,.5,.96,.34,.5,.63,-.91,.5],[.8,.4,.35]);}
  function moving(k){const x=-.85+k*.31;tri([x,-.81,-.2,x+.78,-.56,-.2,x+.33,.94,-.2],[.84,.18,.19]);tri([-.82,-.53,.35,.82,-.13,.35,.21,.83,.35],[.21,.47,.88]);}
  function copy(a,b,mask){g.bindFramebuffer(g.READ_FRAMEBUFFER,a.f);g.bindFramebuffer(g.DRAW_FRAMEBUFFER,b.f);g.blitFramebuffer(0,0,S,S,0,0,S,S,mask,g.NEAREST);return g.getError()}
  function pixels(a,res){if(a.samples){if(copy(a,res,g.COLOR_BUFFER_BIT)!==g.NO_ERROR)throw Error("resolve failed");a=res}g.bindFramebuffer(g.FRAMEBUFFER,a.f);const out=new Uint8Array(S*S*4);g.readPixels(0,0,S,S,g.RGBA,g.UNSIGNED_BYTE,out);if(g.getError())throw Error("read failed");return out}
  const sampleIntersection=Array.from(caps.colorSamples).filter(x=>Array.from(caps.depthSamples).includes(x)&&x>0);
  const plans=[0,...(sampleIntersection.length?[Math.min(...sampleIntersection)]:[])];
  for(const samples of plans){const a=fb(samples),cached=fb(samples),work=fb(samples),resolved=fb(0);bind(cached);clear();staticBody();const ref=[];for(let i=0;i<5;i++){bind(a);clear();staticBody();moving(i);ref.push(pixels(a,resolved))}
   const errors=[],comparisons=[];
   for(let i=0;i<5;i++){const e=copy(cached,work,g.COLOR_BUFFER_BIT|g.DEPTH_BUFFER_BIT);errors.push(e);if(e)continue;bind(work);moving(i);const got=pixels(work,resolved),expected=ref[i];let different=0,max=0;for(let j=0;j<got.length;j++){if(got[j]!==expected[j])different++;max=Math.max(max,Math.abs(got[j]-expected[j]))}comparisons.push({pose:i,different,max,bytes:got.length})}
   // Control: clearing depth after the static copy must change pixels because
   // the moving blue triangle is behind some cached static geometry.
   let control=null;
   if(errors.every(x=>!x)){const e=copy(cached,work,g.COLOR_BUFFER_BIT);if(e)throw Error("color control");bind(work);g.clear(g.DEPTH_BUFFER_BIT);moving(2);const pix=pixels(work,resolved);control=pix.reduce((n,x,j)=>n+Number(x!==ref[2][j]),0)}
   rows.push({samples,copyErrors:errors,comparisons,allExact:comparisons.length===5&&comparisons.every(x=>x.different===0),depthOmissionMismatchBytes:control});
  }
  return {caps,available:true,rows,releaseReady:false,scope:"Synthetic overlapping polygons in actual iPhone-profile WebKit WebGL2 framebuffer. Not anatomy app, not physical device; exact within same framebuffer path only."};
 });
 if(result.available){const single=result.rows.find(x=>x.samples===0);assert(single.allExact&&single.depthOmissionMismatchBytes>0);}
 console.log("V077_STATIC_DEPTH_CACHE_CAPS "+JSON.stringify(result));
}finally{await b.close()}
