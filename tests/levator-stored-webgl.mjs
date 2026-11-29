import {chromium} from 'playwright';
import assert from 'node:assert/strict';
import {createServer} from 'node:http';
import {readFile} from 'node:fs/promises';
import {resolve,join} from 'node:path';
const asset=resolve(process.env.QA_ASSET),modulePath=resolve('engine/levator-stored-playback.mjs');
const routes={'/':'<!doctype html><meta charset="utf-8"><canvas width="320" height="320"></canvas>',
 '/engine.mjs':modulePath,'/manifest.json':join(asset,'manifest.json'),
 '/positions.f32':join(asset,'positions.f32'),'/triangles.u32':join(asset,'triangles.u32')};
const server=createServer(async(req,res)=>{
  try{
    const route=routes[req.url];
    if(!route){res.writeHead(404).end();return;}
    const type=req.url==='/ '||req.url==='/'?'text/html':req.url.endsWith('.mjs')?'text/javascript':req.url.endsWith('.json')?'application/json':'application/octet-stream';
    res.writeHead(200,{'Content-Type':type});res.end(req.url==='/'?route:await readFile(route));
  }catch{res.writeHead(500).end();}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));
let browser;
try{
  browser=await chromium.launch({headless:true,args:['--enable-unsafe-swiftshader']});
  const page=await browser.newPage();
  await page.goto('http://127.0.0.1:'+server.address().port+'/');
  const report=await page.evaluate(async()=>{
    const {loadLevatorSurface}=await import('/engine.mjs');
    const asset=await loadLevatorSurface('/manifest.json');
    const m=await (await fetch('/manifest.json')).json();
    const gl=document.querySelector('canvas').getContext('webgl2',{preserveDrawingBuffer:true});
    if(!gl)throw new Error('WebGL2 unavailable');
    const shader=(kind,src)=>{const s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw new Error(gl.getShaderInfoLog(s));return s;};
    const p=gl.createProgram();
    gl.attachShader(p,shader(gl.VERTEX_SHADER,'#version 300 es\nin vec3 position;void main(){gl_Position=vec4(position,1.0);}'));
    gl.attachShader(p,shader(gl.FRAGMENT_SHADER,'#version 300 es\nprecision mediump float;out vec4 color;void main(){color=vec4(0.8,0.25,0.2,1.0);}'));
    gl.linkProgram(p);if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(p));
    gl.useProgram(p);
    const v=gl.createBuffer(),i=gl.createBuffer();
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,i);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,asset.triangles,gl.STATIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER,v);
    const loc=gl.getAttribLocation(p,'position');gl.enableVertexAttribArray(loc);gl.vertexAttribPointer(loc,3,gl.FLOAT,false,0,0);
    const controls=m.frameControls,frames=controls.map(c=>asset.world(asset.sample(c.elev,c.neck)));
    const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
    for(const f of frames)for(let j=0;j<f.length;j++){const k=j%3;lo[k]=Math.min(lo[k],f[j]);hi[k]=Math.max(hi[k],f[j]);}
    const mid=lo.map((x,j)=>(x+hi[j])/2),scale=1.8/Math.max(...hi.map((x,j)=>x-lo[j]));
    const pixels=new Uint8Array(320*320*4),counts=[],elapsed=[];
    gl.viewport(0,0,320,320);gl.enable(gl.DEPTH_TEST);
    for(const f of frames){
      const start=performance.now();
      for(let j=0;j<f.length;j++)f[j]=(f[j]-mid[j%3])*scale;
      gl.bufferData(gl.ARRAY_BUFFER,f,gl.DYNAMIC_DRAW);
      gl.clearColor(0,0,0,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.drawElements(gl.TRIANGLES,asset.triangles.length,gl.UNSIGNED_INT,0);
      gl.readPixels(0,0,320,320,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
      if(gl.getError()!==gl.NO_ERROR)throw new Error('WebGL error');
      let count=0;for(let j=0;j<pixels.length;j+=4)if(pixels[j]>0)count++;
      counts.push(count);elapsed.push(performance.now()-start);
    }
    return {frames:frames.length,pixelsPerFrame:counts,maxRenderReadbackMs:Math.max(...elapsed),rangeRejected:asset.sample(asset.first,controls[0].neck+.01)===null,softwareOrHeadless:true,productAccepted:false};
  });
  assert.equal(report.frames,Number(process.env.QA_EXPECTED_FRAMES||'9'));assert.ok(report.pixelsPerFrame.every(n=>n>100));assert.ok(report.rangeRejected);
  console.log('LEVATOR_WEBGL_SMOKE_REPORT '+JSON.stringify(report));
}finally{await browser?.close();await new Promise(r=>server.close(r));}
