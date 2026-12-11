"use client";
import {useEffect, useId, useRef, useState} from "react";

const vertices = Array.from({length:6}, (_,i)=>{
  const angle=(i*60-90)*Math.PI/180;
  return [76+49*Math.cos(angle),68+49*Math.sin(angle)];
});
const inset = p => p.map((v,k)=>[76,68][k]+.79*(v-[76,68][k]));

function ResonanceDiagram(){
  const [clouds,showClouds]=useState(true), [progress,setProgress]=useState(0);
  const [playing,play]=useState(()=>!window.matchMedia("(prefers-reduced-motion: reduce)").matches);
  const phase=useRef(0);
  useEffect(()=>{
    if(!playing)return;
    let handle,previous;
    function animate(time){
      if(previous!==undefined)phase.current=(phase.current+Math.min(100,time-previous)/4400)%1;
      previous=time;
      setProgress(Math.max(0,Math.min(1,.5-.85*Math.cos(2*Math.PI*phase.current))));
      handle=requestAnimationFrame(animate);
    }
    handle=requestAnimationFrame(animate);
    return ()=>cancelAnimationFrame(handle);
  },[playing]);
  return <div className="resonanceBody">
    <div className="resonanceFigures">
      <figure><svg viewBox="0 0 152 136" role="img" aria-label="Benzene with alternating bond lines changing between two Kekulé drawings">
        <polygon points={vertices.map(p=>p.join(",")).join(" ")} fill="none" stroke="currentColor" strokeWidth="3"/>
        {vertices.map((v,i)=>{
          const a=inset(v),b=inset(vertices[(i+1)%6]), amount=i%2?progress:1-progress;
          return <line key={i} x1={a[0]} y1={a[1]} x2={a[0]+amount*(b[0]-a[0])} y2={a[1]+amount*(b[1]-a[1])}
            opacity={Math.min(1,amount*4)} stroke="#246879" strokeWidth="3.5" strokeLinecap="round"/>;
        })}
      </svg><figcaption>Kekulé drawings · {progress<.05?"A":progress>.95?"B":"A ↔ B"}</figcaption></figure>
      {clouds && <figure><svg viewBox="0 0 152 136" role="img" aria-label="Six overlapping p orbitals form continuous pi density above and below the carbon plane">
        {[88,48].map((y,i)=><g key={y}>
          {i===1 && <polygon points="21,68 48,52 104,52 131,68 104,84 48,84" stroke="currentColor" strokeWidth="2.5" fill="none"/>}
          <g fill={i?"#387c92":"#716d9f"} className="pLobes">{[[21,68],[48,52],[104,52],[131,68],[104,84],[48,84]].map(([x,plane])=>
            <ellipse key={x+"-"+plane} cx={x} cy={plane+(i?-15:15)} rx="9" ry="15"/>)}</g>
          <g className="piEnvelope" fill="none" stroke={i?"#387c92":"#716d9f"}>
            <ellipse cx="76" cy={y} rx="49" ry="14" strokeWidth="18" opacity=".22"/>
            <ellipse cx="76" cy={y} rx="49" ry="14" strokeWidth="10" opacity=".48"/>
          </g>
        </g>)}
      </svg><figcaption>p orbitals → π cloud</figcaption></figure>}
    </div>
    <p>The two drawings describe the same ring. Six p orbitals overlap around benzene, spreading six π electrons above and below the carbon plane. The cloud stays continuous as the drawing changes. In benzene, all six C–C bonds have the same length.</p>
    <div className="resonanceControls"><button type="button" onClick={()=>play(!playing)}>{playing?"Pause drawings":"Play drawings"}</button>
      <label>A <input aria-label="Benzene resonance drawings" type="range" min="0" max="100" value={Math.round(progress*100)}
        onChange={e=>{const value=Number(e.target.value)/100;play(false);setProgress(value);phase.current=Math.acos((.5-value)/.85)/(2*Math.PI);}}/> B</label>
      <label><input type="checkbox" checked={clouds} onChange={e=>showClouds(e.target.checked)}/> Electron clouds</label></div>
  </div>;
}

export default function Resonance(){
  const [open,setOpen]=useState(false),[pinned,pin]=useState(false);
  const id=useId(),button=useRef(null);
  function close(){pin(false);setOpen(false);}
  return <div className="resonance" onPointerEnter={e=>{if(e.pointerType==="mouse")setOpen(true);}}
    onPointerLeave={()=>{if(!pinned)setOpen(false);}}
    onBlur={e=>{if(!e.currentTarget.contains(e.relatedTarget))close();}}
    onKeyDown={e=>{if(e.key==="Escape" && open){e.preventDefault();e.stopPropagation();button.current.focus();close();}}}>
    <button type="button" ref={button} aria-controls={id} aria-expanded={open} onFocus={()=>setOpen(true)}
      onClick={()=>{if(pinned)close();else{pin(true);setOpen(true);}}}>Explain resonance</button>
    <div id={id} hidden={!open}>{open && <ResonanceDiagram/>}</div>
  </div>;
}
