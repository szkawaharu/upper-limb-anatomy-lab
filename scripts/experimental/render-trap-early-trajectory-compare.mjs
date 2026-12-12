import {webkit,devices} from 'playwright';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const url='http://127.0.0.1:8730/';
const out='test-results/edge-frames/';
const json=p=>JSON.parse(readFileSync(p,'utf8'));
const pin=json('test-results/isolation/frames.json');
const angles=[11,12,12.5,13,13.5,14,14.5,15];
const seq=[...angles.map(angle=>({leg:'up',angle})),
           ...angles.slice(0,-1).reverse().map(angle=>({leg:'down',angle}))];
const names={back:'back-off-trap-04-15.png',oblique:'initial-off-trap-04-15.png'};
const b=await webkit.launch();
const records=[];
try {
  const page=await b.newPage(devices['iPhone 13']);
  page.setDefaultTimeout(60000);
  page.on('pageerror',e=>console.log('EDGE_PAGE_ERROR',e.message));
  await page.route(url,async route=>{
    const response=await route.fetch(), html=await response.text();
    const needle='window.__labMuscleEngineV073=';
    const anchor=" const gpuOn=$('v73Backend').value!=='cpu'&&v73Renderer.draw(f,m.g,matrices,color);";
    assert.equal(html.split(needle).length,2);
    assert.equal(html.split(anchor).length,2);
    const helper=`window.__edgePinCamera=c=>{state.zoom=c.zoom;state.target=c.target;state.yaw=c.yaw;state.pitch=c.pitch;autoFit=false;request();};
    window.__nativeVolumeProbe={mode:'original',frame:null,seen:null,mesh:null};`;
    const hook=`if(spec.id==='v59TrapUpper'&&!v56DrawMirror){
      const p=window.__nativeVolumeProbe;
      const cameraRig={a:f.a,b:f.b,scapula:v58Anchor('scapula'),scale:atlasScale};
      if(p.mode==='hidden'){
        p.seen={mode:p.mode,angle:settings.elev,cameraRig}; return true;
      }
      if(p.mode==='native'&&p.frame&&p.frame.angle===settings.elev){
        const d=p.frame;
        if(!p.mesh){p.mesh=gpu(mesh(d.pts,d.faces));}
        gl.useProgram(program);drawPart(p.mesh,ID,OR,color,1,1);
        p.seen={mode:p.mode,angle:settings.elev,sha256:d.sha256,cameraRig,vertices:d.pts.length};
        return true;
      }
      p.seen={mode:'original',angle:settings.elev,cameraRig};
    }`;
    await route.fulfill({response,body:html.replace(needle,()=>helper+'\n'+needle).replace(anchor,()=>hook+'\n'+anchor)});
  });
  const change=(id,v)=>page.locator('#'+id).evaluate((x,v)=>{
    if(typeof v==='boolean')x.checked=v;else x.value=String(v);
    x.dispatchEvent(new Event('input',{bubbles:true}));
    x.dispatchEvent(new Event('change',{bubbles:true}));
  },v);
  await page.goto(url,{waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>typeof window.__labNormalTrapReference==='function');
  await change('normalTrapEnable',true);
  await page.waitForFunction(()=>window.__labNormalTrapReference()?.rendered,undefined,{timeout:90000});
  await page.waitForFunction(()=>{
    const t=document.querySelector('#v58Status')?.textContent??'';
    return t.includes('取得済み')&&!t.includes('取得中');
  },undefined,{timeout:180000});
  await change('normalTrapEnable',false);
  await page.locator('#elev').evaluate(x=>{x.step='any';});
  const old=pin.find(x=>x.name===names.back); assert.ok(old?.camera);
  for(const mode of ['original','hidden','earlyReference']){
    const preview=mode==='earlyReference';
    await change('normalTrapEnable',preview);
    await page.evaluate(({mode,camera})=>{
      Object.assign(window.__nativeVolumeProbe,{mode,frame:null,seen:null,mesh:null});
      window.__edgePinCamera(camera);
    },{mode,camera:old.camera});
    for (const key of seq){
      const angle=key.angle;
      await page.evaluate(()=>{window.__nativeVolumeProbe.seen=null;});
      await change('elev',angle);
      assert.equal(Number(await page.locator('#elev').inputValue()),angle);
      const probe=preview?await page.waitForFunction(()=>{
        const d=window.__labNormalTrapReference();
        return d?.enabled&&d.rendered&&!d.suppressed;
      },undefined,{timeout:20000}):await page.waitForFunction(({mode,angle})=>{
        const d=window.__nativeVolumeProbe.seen;
        return d?.mode===mode&&d.angle===angle;
      },{mode,angle},{timeout:20000});
      await probe.dispose();
      await page.evaluate(()=>new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(done))));
      const d=await page.evaluate(()=>({seen:window.__nativeVolumeProbe.seen,
        camera:window.__labCamera(),diag:window.__labNormalTrapReference()}));
      assert.equal(d.diag.enabled,preview);assert.equal(d.diag.suppressed,false);
      if(!preview) assert.equal(d.seen.cameraRig.scale,.00555);
      for(const k of ['zoom','pitch','yaw']) assert.ok(Math.abs(d.camera[k]-old.camera[k])<1e-8,k);
      assert.deepEqual(d.camera.canvas,old.camera.canvas);
      assert.ok(d.camera.target.every((x,j)=>Math.abs(x-old.camera.target[j])<1e-8));
      const name=[mode,key.leg,String(angle)].join('-')+'.png';
      await page.locator('#viewer').screenshot({path:out+name,timeout:20000});
      records.push({key,mode,name,camera:d.camera,seen:d.seen,trial:d.diag});
      writeFileSync(out+'frames.json',JSON.stringify(records,null,2)+'\n');
    }
  }
} finally {await b.close();}
