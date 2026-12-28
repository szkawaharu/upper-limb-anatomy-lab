/* Research-only empirical WebGL2 four-sample reconstruction test.
   Not a production renderer or a change in quality. */
import fs from 'node:fs';import path from 'node:path';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const O=path.resolve('test-results/v077-sample-resolve-0900');fs.mkdirSync(O,{recursive:true});
const browser=await webkit.launch({headless:true});let report;
try{
 const ctx=await browser.newContext(devices['iPhone 13']),page=await ctx.newPage();await page.setContent('<canvas id="c" width="64" height="64"></canvas>');
 report=await page.evaluate(()=>{
  const c=document.querySelector('canvas'),gl=c.getContext('webgl2',{alpha:false,antialias:true,depth:true,preserveDrawingBuffer:false});if(!gl)throw Error('no WebGL2');
  const samples=gl.getParameter(gl.SAMPLES),depth=gl.getParameter(gl.DEPTH_BITS);if(samples!==4)throw Error('expected 4 ordinary samples');
  const compile=(v,f)=>{const make=(kind,s)=>{const q=gl.createShader(kind);gl.shaderSource(q,s);gl.compileShader(q);if(!gl.getShaderParameter(q,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(q));return q};const p=gl.createProgram(),a=make(gl.VERTEX_SHADER,v),b=make(gl.FRAGMENT_SHADER,f);gl.attachShader(p,a);gl.attachShader(p,b);gl.linkProgram(p);if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(p));gl.deleteShader(a);gl.deleteShader(b);return p};
  const tex=(w,h)=>{const t=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,t);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,w,h,0,gl.RGBA,gl.UNSIGNED_BYTE,null);return t};
  function target(w,h,ms=false,dep=false){
   const f=gl.createFramebuffer();gl.bindFramebuffer(gl.FRAMEBUFFER,f);let color=null,t=null,d=null;if(ms){color=gl.createRenderbuffer();gl.bindRenderbuffer(gl.RENDERBUFFER,color);gl.renderbufferStorageMultisample(gl.RENDERBUFFER,4,gl.RGBA8,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.RENDERBUFFER,color)}else{t=tex(w,h);gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,t,0)}
   if(dep){d=gl.createRenderbuffer();gl.bindRenderbuffer(gl.RENDERBUFFER,d);if(ms)gl.renderbufferStorageMultisample(gl.RENDERBUFFER,4,gl.DEPTH_COMPONENT24,w,h);else gl.renderbufferStorage(gl.RENDERBUFFER,gl.DEPTH_COMPONENT24,w,h);gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.RENDERBUFFER,d)}
   if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('incomplete');return {f,t,color,d,w,h,ms}
  }
  const vao=gl.createVertexArray();gl.bindVertexArray(vao);const ms=target(8,8,true),res=target(8,8);
  function resolve(a,b){gl.bindFramebuffer(gl.READ_FRAMEBUFFER,a.f);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,b.f);gl.blitFramebuffer(0,0,a.w,a.h,0,0,b.w,b.h,gl.COLOR_BUFFER_BIT,gl.NEAREST);if(gl.getError())throw Error('resolve failed')}
  const rect=compile('#version 300 es\nuniform vec2 endPoint;void main(){vec2 v=gl_VertexID==0?vec2(0.):gl_VertexID==1?vec2(1.,0.):gl_VertexID==2?vec2(0.,1.):vec2(1.);gl_Position=vec4(v*endPoint/4.-1.,0.,1.);}','#version 300 es\nprecision highp float;out vec4 frag;void main(){frag=vec4(1.);}');
  const ep=gl.getUniformLocation(rect,'endPoint');
  function cdf(x,y){gl.bindFramebuffer(gl.FRAMEBUFFER,ms.f);gl.viewport(0,0,8,8);gl.disable(gl.DEPTH_TEST);gl.disable(gl.BLEND);gl.disable(gl.DITHER);gl.clearColor(0.,0.,0.,1.);gl.clear(gl.COLOR_BUFFER_BIT);gl.useProgram(rect);gl.uniform2f(ep,2+x,2+y);gl.drawArrays(gl.TRIANGLE_STRIP,0,4);resolve(ms,res);gl.bindFramebuffer(gl.FRAMEBUFFER,res.f);const p=new Uint8Array(4);gl.readPixels(2,2,1,1,gl.RGBA,gl.UNSIGNED_BYTE,p);if(gl.getError())throw Error('cdf');return Math.round(p[0]*4/255)}
  const thresholds=[0,...Array.from({length:16},(_,i)=>(i+.5)/16),1],grid=thresholds.map(y=>thresholds.map(x=>cdf(x,y))),pattern=[];
  for(let j=1;j<grid.length;j++)for(let i=1;i<grid[j].length;i++){const n=grid[j][i]-grid[j-1][i]-grid[j][i-1]+grid[j-1][i-1];if(n)pattern.push({x:[thresholds[i-1],thresholds[i]],y:[thresholds[j-1],thresholds[j]],n})}
  if(pattern.reduce((a,p)=>a+p.n,0)!==4||pattern.some(x=>x.n!==1))throw Error('CDF sample count');
  const xs=pattern.map(x=>x.x).sort((a,b)=>a[0]-b[0]),ys=pattern.map(x=>x.y).sort((a,b)=>a[0]-b[0]);
  function locate(bounds,axis,index){let [l,h]=bounds;for(let k=0;k<16;k++){const m=(l+h)/2,n=axis===0?cdf(m,1):cdf(1,m);if(n>index)h=m;else l=m}return {bounds:[l,h],coordinate:Math.round((l+h)*.5*256)/256}}
  const found=pattern.map(p=>({x:locate(p.x,0,xs.findIndex(q=>q[0]===p.x[0])),y:locate(p.y,1,ys.findIndex(q=>q[0]===p.y[0]))}));const rawPoints=found.map(p=>[p.x.coordinate,p.y.coordinate]);const points=rawPoints.map(([x,y])=>[Math.round(x*8)/8,Math.round(y*8)/8]);
  // A scene with orthographic interpolation and actual shader-like nonlinear
  // varyings. Separate-sample projection tested with and without center correction.
  const w=48,h=44,M=target(w,h,true,true),R=target(w,h),single=Array.from({length:4},()=>target(w,h,false,true)),avg=target(w,h);
  const v=compile('#version 300 es\nprecision highp float;layout(location=0)in vec3 p;layout(location=1)in vec3 n;uniform highp vec2 shift;uniform vec2 size;out mediump vec3 N;out mediump vec3 W;void main(){gl_Position=vec4(p.xy+shift*2./size,p.z,1.);N=n;W=p;}',
  '#version 300 es\nprecision mediump float;in mediump vec3 N;in mediump vec3 W;uniform vec3 color;uniform float opacity;uniform highp vec2 shift;uniform int mode;out vec4 frag;void main(){vec3 nn=N,ww=W;if(mode==2){nn+=shift.x*dFdx(N)+shift.y*dFdy(N);ww+=shift.x*dFdx(W)+shift.y*dFdy(W);}else if(mode==3){highp vec3 xn=N,xw=W;xn+=shift.x*dFdx(xn)+shift.y*dFdy(xn);xw+=shift.x*dFdx(xw)+shift.y*dFdy(xw);nn=xn;ww=xw;}if(mode==0){frag=vec4(color,opacity);return;}vec3 n=normalize(nn);vec3 a=normalize(vec3(-0.42,0.78,0.63)),b=normalize(vec3(0.77,0.36,-0.33));float diffuse=.43+.40*max(0.,dot(n,a))+.20*max(0.,dot(n,b));float grain=sin(ww.x*71.+sin(ww.y*32.)*1.8)*sin(ww.y*109.+ww.z*57.);float weave=sin(ww.y*64.+ww.x*27.);vec3 rgb=color*diffuse*(.94+.055*weave+.028*grain);rgb+=vec3(.055,.065,.078)*pow(max(0.,dot(reflect(-a,n),normalize(vec3(.4,.5,1.)))),22.);frag=vec4(rgb,opacity);}');
  const data=new Float32Array([
   -.91,-.81,.2,.1,.8,.6, .86,-.66,.3,.4,.1,.9, -.23,.93,.1,.7,.2,.6,
   -.72,.77,-.1,.7,.1,.3, .91,.20,-.2,.2,.8,.2, .28,-.95,-.3,.3,.4,.7,
   -.88,-.1,-.42,.0,1.,.1,.76,.9,-.44,.1,.2,.8,.93,-.72,-.45,.8,.2,.3
  ]),vbo=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,3,gl.FLOAT,false,24,0);gl.enableVertexAttribArray(1);gl.vertexAttribPointer(1,3,gl.FLOAT,false,24,12);
  const uniforms=Object.fromEntries(['shift','size','mode','color','opacity'].map(n=>[n,gl.getUniformLocation(v,n)]));
  function draw(t,shift,mode,transparent){
   gl.bindFramebuffer(gl.FRAMEBUFFER,t.f);gl.viewport(0,0,w,h);gl.disable(gl.DITHER);gl.disable(gl.BLEND);gl.enable(gl.DEPTH_TEST);gl.depthMask(true);gl.clearColor(.053,.091,.145,1);gl.clearDepth(1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
   gl.useProgram(v);gl.uniform2f(uniforms.shift,...shift);gl.uniform2f(uniforms.size,w,h);gl.uniform1i(uniforms.mode,mode);
   gl.uniform3f(uniforms.color,.81,.36,.24);gl.uniform1f(uniforms.opacity,1);gl.drawArrays(gl.TRIANGLES,0,3);
   gl.uniform3f(uniforms.color,.28,.62,.44);gl.drawArrays(gl.TRIANGLES,3,3);
   if(transparent){gl.enable(gl.BLEND);gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);gl.depthMask(false);gl.uniform3f(uniforms.color,.65,.64,.48);gl.uniform1f(uniforms.opacity,.34);gl.drawArrays(gl.TRIANGLES,6,3);gl.disable(gl.BLEND);gl.depthMask(true)}
  }
  const comb=compile('#version 300 es\nvoid main(){vec2 p=gl_VertexID==0?vec2(-1.,-1.):gl_VertexID==1?vec2(3.,-1.):vec2(-1.,3.);gl_Position=vec4(p,0.,1.);}',
  '#version 300 es\nprecision highp float;uniform sampler2D t0,t1,t2,t3;out vec4 frag;void main(){ivec2 p=ivec2(gl_FragCoord.xy);frag=(texelFetch(t0,p,0)+texelFetch(t1,p,0)+texelFetch(t2,p,0)+texelFetch(t3,p,0))*.25;}');
  const read=t=>{gl.bindFramebuffer(gl.FRAMEBUFFER,t.f);const b=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,b);if(gl.getError())throw Error('read');return b};
  const result=[];
  for(const transparent of [false,true])for(const kind of ['solid','nonlinear']){
   draw(M,[0,0],kind==='solid'?0:1,transparent);resolve(M,R);const base=read(R);
   for(const correction of [0,2,3]){
    single.forEach((t,i)=>draw(t,[.5-points[i][0],.5-points[i][1]],kind==='solid'?0:correction||1,transparent));
    gl.bindFramebuffer(gl.FRAMEBUFFER,avg.f);gl.viewport(0,0,w,h);gl.disable(gl.DEPTH_TEST);gl.disable(gl.BLEND);gl.useProgram(comb);single.forEach((t,i)=>{gl.activeTexture(gl.TEXTURE0+i);gl.bindTexture(gl.TEXTURE_2D,t.t);gl.uniform1i(gl.getUniformLocation(comb,'t'+i),i)});gl.drawArrays(gl.TRIANGLES,0,3);let b=read(avg),diff=0,over1=0,over8=0,max=0;
    for(let i=0;i<b.length;i+=4){let d=Math.max(...[0,1,2].map(k=>Math.abs(b[i+k]-base[i+k])));diff+=d>0;over1+=d>1;over8+=d>8;max=Math.max(max,d)}
    const each=single.map(read),resolveModes={};
    for(const [name,round] of [['floor',x=>Math.floor(x)],['halfUp',x=>Math.floor(x+.5)],['tieEven',x=>{const k=Math.floor(x);return x-k===.5?k+(k&1):Math.round(x)}]]){let diff=0,over1=0,over8=0,max=0;for(let i=0;i<base.length;i+=4){const dd=Math.max(...[0,1,2].map(j=>Math.abs(round(each.reduce((s,b)=>s+b[i+j],0)/4)-base[i+j])));diff+=dd>0;over1+=dd>1;over8+=dd>8;max=Math.max(max,dd)}resolveModes[name]={diff,over1,over8,max}}
    result.push({kind,transparent,correction,diff,over1,over8,max,total:w*h,exact:diff===0,resolveModes})
   }
  }
  return {scope:'Empirical four-sample pattern and synthetic separate-sample reconstruction; not actual anatomical scene or real-device proof.',samples,depth,thresholds,pattern,found,rawPoints,points,result,error:gl.getError(),releaseReady:false}
 });
 fs.writeFileSync(path.join(O,'receipt.json'),JSON.stringify(report,null,2));console.log(JSON.stringify(report,null,2));assert.equal(report.error,0);
}finally{if(report)fs.writeFileSync(path.join(O,'receipt.json'),JSON.stringify(report,null,2));await browser.close()}

