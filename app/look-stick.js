import {useEffect, useRef} from "react";

export default function LookStick({turn}){
  const control=useRef(null);
  const stick=useRef({id:null,x:0,y:0,frame:0,time:0});
  const callback=useRef(turn);
  useEffect(()=>{callback.current=turn},[turn]);

  function release(){
    const s=stick.current;
    cancelAnimationFrame(s.frame);
    s.id=null;
    control.current?.style.setProperty("--dx","0px");
    control.current?.style.setProperty("--dy","0px");
  }
  useEffect(()=>{
    window.addEventListener("blur",release);
    return ()=>{release();window.removeEventListener("blur",release)};
  },[]);
  function update(e){
    const s=stick.current;
    if(e.pointerId!==s.id)return;
    const r=e.currentTarget.getBoundingClientRect();
    const radius=r.width*.32;
    const dx=(e.clientX-r.left-r.width/2)/radius;
    const dy=(e.clientY-r.top-r.height/2)/radius;
    const limit=Math.max(1,Math.hypot(dx,dy));
    s.x=dx/limit;s.y=dy/limit;
    control.current.style.setProperty("--dx",s.x*radius+"px");
    control.current.style.setProperty("--dy",s.y*radius+"px");
  }
  function tick(now){
    const s=stick.current;
    if(s.id===null)return;
    const step=Math.min(50,now-s.time)*.002;
    s.time=now;
    if(Math.hypot(s.x,s.y)>.08)callback.current(s.x*step,s.y*step);
    s.frame=requestAnimationFrame(tick);
  }
  return <button type="button" ref={control} className="lookStick" aria-label="Look joystick. Drag and hold to turn, or use arrow keys."
    onPointerDown={e=>{
      const s=stick.current;
      if(s.id!==null || e.button!==0)return;
      s.id=e.pointerId;e.currentTarget.setPointerCapture(e.pointerId);
      update(e);s.time=performance.now();s.frame=requestAnimationFrame(tick);
    }}
    onPointerMove={update} onPointerUp={release} onPointerCancel={release} onLostPointerCapture={release}
    onKeyDown={e=>{
      const delta={ArrowLeft:[-.09,0],ArrowRight:[.09,0],ArrowUp:[0,-.09],ArrowDown:[0,.09]}[e.key];
      if(delta){e.preventDefault();turn(...delta);}
    }}><span aria-hidden="true"/></button>;
}
