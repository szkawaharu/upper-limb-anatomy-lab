// Local prototype: apply a whole pose only when the exact assets for its latest
// requested angle are available. One prepare operation runs at a time.
export function makePoseGate({allowed,prepare,apply}){
  let seq=0,queued=null,current=null,running=false,error=null,
    committed=null,skipped=0,requested=null;
  async function drain(){
    if(running)return;
    running=true;
    try{
      while(queued){
        const next=queued;
        queued=null;current=next;
        try{
          if(!allowed(next.angle)){if(next.id===seq)error='pose scope changed';continue}
          const ready=await prepare(next.angle);
          if(next.id!==seq){skipped++;continue}
          if(!ready||!allowed(next.angle)){error='pose data unavailable';continue}
          if(apply(next.angle)!==true){error='pose application refused';continue}
          committed=next.angle;error=null;
        }catch(e){
          if(next.id===seq)error=String(e?.message??e);
          else skipped++;
        }finally{current=null}
      }
    }finally{running=false}
  }
  return Object.freeze({
    propose(angle){
      if(!allowed(angle))return false;
      if(requested===angle&&(queued!=null||current!=null)&&error===null)return true;
      requested=angle;error=null;queued={id:++seq,angle};void drain();return true;
    },
    cancel(){seq++;queued=null;requested=null;error=null},
    read:()=>({requested,busy:running,queued:queued?.angle??null,current:current?.angle??null,committed,skipped,error})
  });
}
