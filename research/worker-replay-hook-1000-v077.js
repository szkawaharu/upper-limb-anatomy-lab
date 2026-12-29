/* Research worker replay harness inside the exact ordinary viewer IIFE. */
window.__qaWorkerTest={
 client:null,version:0,
 async clientReady(){
  if(this.client)return;const w=new Worker('/research/worker-replay-1000-v077.js');let n=0;const waiting=new Map();
  w.onmessage=e=>{const p=waiting.get(e.data.id);if(p){waiting.delete(e.data.id);clearTimeout(p.t);p.resolve(e.data)}};
  w.onerror=e=>{for(const p of waiting.values()){clearTimeout(p.t);p.reject(Error('worker error '+e.message))}waiting.clear()};
  this.client={w,send(type,payload,transfer=[]){return new Promise((resolve,reject)=>{const id=++n,t=setTimeout(()=>{waiting.delete(id);reject(Error('Worker timeout '+type))},150000);waiting.set(id,{resolve,reject,t});w.postMessage({id,type,payload},transfer)})}}
 },
 async compare(elev,plane,camera,moving=false,translucent=false){
  await this.clientReady();const before=__qaP53.setup(elev,plane,camera);
  if(translucent){$('scapulaDisplay').value='translucent';update()}
  v572Moving=moving;v572Pending=false;
  // All exact live GPU resources were recorded by the injected viewer capture.
  const t0=performance.now(),snap=__qaWorkerCapture.snapshot(translucent?0:this.version),snapMs=performance.now()-t0,bytes=snap.bytes,srcVersion=snap.version,nBuffers=snap.buffers.length;
  const transfer=snap.buffers.flatMap(x=>ArrayBuffer.isView(x.src)?[x.src.buffer]:x.src instanceof ArrayBuffer?[x.src]:[]);
  const up0=performance.now(),up=await this.client.send('snapshot',snap,transfer);const uploadWall=performance.now()-up0;if(!up.ok)throw Error(up.error);this.version=srcVersion;
  const t1=performance.now();__qaWorkerCapture.begin();render();const origSubmit=performance.now()-t1;gl.finish();const origFinish=performance.now()-t1,w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const origRead=performance.now()-t1;const commands=__qaWorkerCapture.end(),err=gl.getError();if(err)throw Error('original GL error '+err);
  const meta=__qaP53.meta(),count=commands.filter(x=>x[0]==='drawElements').length;if(!count||meta.visible.length!==17)throw Error('ordinary renderer not exercised');
  const heartbeat=[];let last=performance.now();const timer=setInterval(()=>{const now=performance.now();heartbeat.push(now-last);last=now},10);
  const wk0=performance.now(),promise=this.client.send('render',{width:w,height:h,commands}),postMs=performance.now()-wk0,rr=await promise;clearInterval(timer);const workerWall=performance.now()-wk0;if(!rr.ok)throw Error(rr.error);if(rr.width!==w||rr.height!==h||rr.raw.length!==raw.length)throw Error('worker size mismatch');
  function dif(a,b){let cnt=0,mx=0,sum=0;for(let i=0;i<a.length;i+=4){let q=0;for(let j=0;j<4;j++){const n=Math.abs(a[i+j]-b[i+j]);q=Math.max(q,n);sum+=n}if(q)cnt++;mx=Math.max(mx,q)}return {changedPixels:cnt,maxCodeDiff:mx,meanChannelDiff:sum/a.length}}
  function flip(a){const b=new Uint8ClampedArray(a.length),row=w*4;for(let y=0;y<h;y++)b.set(a.subarray(y*row,(y+1)*row),(h-1-y)*row);return b}
  const H=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join('');
  const orig=document.createElement('canvas');orig.width=w;orig.height=h;orig.getContext('2d').putImageData(new ImageData(flip(raw),w,h),0,0);
  const workerView=document.createElement('canvas');workerView.width=w;workerView.height=h;const cx=workerView.getContext('2d',{willReadFrequently:true});cx.drawImage(rr.bitmap,0,0);rr.bitmap.close();const bitmapRaw=cx.getImageData(0,0,w,h).data;
  return {meta,elev,plane,moving,translucent,original:{submitMs:origSubmit,finishMs:origFinish,readMs:origRead,samples:gl.getParameter(gl.SAMPLES),depth:gl.getParameter(gl.DEPTH_BITS),sha:await H(raw)},snapshot:{fullResourceSnapshot:translucent||srcVersion===0,version:srcVersion,copyMs:snapMs,bytes,buffers:nBuffers,uploadWallMs:uploadWall,workerSetupMs:up.setupMs},frame:{commands:commands.length,drawElements:count,bufferUploads:commands.filter(x=>x[0]==='bufferData').length},worker:{submitMs:rr.submitMs,finishMs:rr.finishMs,readMs:rr.readMs,bitmapMs:rr.bitmapMs,wallMs:workerWall,postMs,samples:rr.info.samples,depth:rr.info.depth,sha:await H(rr.raw),heartbeatCount:heartbeat.length,heartbeatMaxMs:heartbeat.length?Math.max(...heartbeat):null,info:rr.info},rawDifference:dif(raw,rr.raw),displayDifference:dif(flip(raw),bitmapRaw),mainPng:orig.toDataURL('image/png'),workerPng:workerView.toDataURL('image/png')}
 }
};
