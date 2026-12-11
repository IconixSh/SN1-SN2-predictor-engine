"use client";
import {useRef, useState} from "react";
import dynamic from "next/dynamic";
import {aromaticCaption, aromaticSegments} from "./aromatic-bonds";
const BondInspector=dynamic(()=>import("./bond-inspector"),{ssr:false});

const colors={C:"#41515a",H:"#c8cecf",N:"#356bc4",O:"#c6483e",P:"#b76c25",S:"#a98917",
  F:"#48894f",Cl:"#40804f",Br:"#944f3c",I:"#805497"};

export default function BuilderModel({mol,anchor,select,attach,busy,preview=false}){
  const [angles,rotate]=useState([.35,-.32]), [zoom,setZoom]=useState(1);
  const [hydrogens,showHydrogens]=useState(true),[hover,highlight]=useState(null);
  const gesture=useRef(null);
  const [inspection,inspect]=useState(null);
  if(!mol.geometry)return <><img className="structure" src={mol.image} alt="Molecule bond-line structure"
    onDragOver={e=>{if(!preview && !busy && e.dataTransfer.types.includes("application/x-molecular-fragment"))e.preventDefault();}}
    onDrop={e=>{const fragment=e.dataTransfer.getData("application/x-molecular-fragment");
      if(fragment && !preview && !busy){e.preventDefault();attach(fragment,anchor);}}}/>
    <small>2D structure · 3D coordinates unavailable.</small></>;
  const {positions,symbols,bonds}=mol.geometry;
  const center=[0,1,2].map(k=>positions.reduce((sum,p)=>sum+p[k],0)/positions.length);
  const radius=Math.max(1,...positions.map(p=>Math.hypot(...p.map((v,k)=>v-center[k]))));
  const scale=124*zoom/radius;
  const [yaw,pitch]=angles;
  const project=p=>{
    const [x,y,z]=p.map((v,k)=>v-center[k]);
    const depth=z*Math.cos(yaw)-x*Math.sin(yaw);
    return [260+scale*(x*Math.cos(yaw)+z*Math.sin(yaw)),152-scale*(y*Math.cos(pitch)-depth*Math.sin(pitch)),depth*Math.cos(pitch)+y*Math.sin(pitch)];
  };
  const points=positions.map(project);
  const parts=[];
  for(const [index,[a,b,order]] of bonds.entries()){
    if(!hydrogens && (symbols[a]==="H" || symbols[b]==="H"))continue;
    const [x,y,z]=points[a], [u,v,w]=points[b];
    const length=Math.hypot(u-x,v-y)||1;
    const offsets=order<=1.5?[0]:order===3?[-4,0,4]:[-2.4,2.4];
    parts.push({z:(z+w)/2,node:<g key={"b"+a+"-"+b} data-bond={index} className="pickBond">
      <title>Inspect {symbols[a]}{a+1} – {symbols[b]}{b+1}</title>
      <line x1={x} y1={y} x2={u} y2={v} stroke="transparent" strokeWidth={14}/>{offsets.map(o=>
      <line key={o} x1={x+o*(y-v)/length} y1={y+o*(u-x)/length}
        x2={u+o*(y-v)/length} y2={v+o*(u-x)/length} stroke="#697975"
        strokeWidth={order<=1.5?3:2}/>)}</g>});
  }
  aromaticSegments(positions,mol.geometry.aromaticStrokes).forEach((segment,i)=>{
    const [a,b]=segment.map(project);
    parts.push({z:(a[2]+b[2])/2,node:<line key={"pi"+i} className="aromaticBond" x1={a[0]} y1={a[1]}
      x2={b[0]} y2={b[1]} stroke="#50605b" strokeWidth={2.5} pointerEvents="none"/>});
  });
  points.forEach(([x,y,z],i)=>{
    const h=symbols[i]==="H";
    if(h&&!hydrogens)return;
    const r=h?4.5:Math.min(15,Math.max(7,scale*.26));
    parts.push({z,node:<g key={i} data-site={h?undefined:i} pointerEvents={h?"none":"auto"}>
      <title>{symbols[i]} {i+1}</title>
      <circle cx={x} cy={y} r={r} fill={colors[symbols[i]]??"#585e73"} stroke={hover===i?"#d77619":anchor===i?"#42b8a1":"#ffffff"} strokeWidth={hover===i||anchor===i?3:1}/>
      {!h&&<text x={x} y={y+3.5} textAnchor="middle" fill="white" fontSize={Math.min(11,r+1)}>{symbols[i]}</text>}</g>});
  });
  if(preview)return <svg className="libraryModel" viewBox="0 0 520 306" role="img" aria-label="3D structure preview">
    {parts.sort((a,b)=>a.z-b.z).map(part=>part.node)}</svg>;
  const site=e=>{
    const id=e.target.closest("[data-site]")?.dataset.site;
    return id===undefined?null:Number(id);
  };
  return <><svg viewBox="0 0 520 306" className="builderModel" aria-label="Rotatable 3D molecule. Drop a fragment on an atom."
    onPointerDown={e=>{if(e.button!==0)return;gesture.current={x:e.clientX,y:e.clientY,site:site(e),bond:e.target.closest("[data-bond]")?.dataset.bond,drag:false};e.currentTarget.setPointerCapture(e.pointerId)}}
    onPointerMove={e=>{const g=gesture.current;if(!g)return;const dx=e.clientX-g.x,dy=e.clientY-g.y;
      if(!g.drag&&Math.hypot(dx,dy)<3)return;g.drag=true;rotate(([a,b])=>[a+dx/85,b+dy/85]);g.x=e.clientX;g.y=e.clientY}}
    onPointerUp={()=>{const g=gesture.current;if(g&&!g.drag){if(g.site!==null)select(g.site);else if(g.bond!==undefined)inspect({geometry:mol.geometry,index:+g.bond});}gesture.current=null}}
    onLostPointerCapture={()=>{gesture.current=null}}
    onDragOver={e=>{if(!busy && e.dataTransfer.types.includes("application/x-molecular-fragment")){e.preventDefault();highlight(site(e));e.dataTransfer.dropEffect="copy"}}}
    onDragLeave={()=>highlight(null)}
    onDrop={e=>{e.preventDefault();highlight(null);const item=e.dataTransfer.getData("application/x-molecular-fragment");
      if(item&&!busy)attach(item,site(e)??anchor)}}>
    {parts.sort((a,b)=>a.z-b.z).map(part=>part.node)}
  </svg>{mol.geometry.aromaticStrokes?.length>0 && <small>{aromaticCaption}</small>}<div className="modelTools"><label><input type="checkbox" checked={hydrogens} onChange={e=>showHydrogens(e.target.checked)}/> Hydrogens</label>
    <label>Zoom <input type="range" min=".5" max="3" step=".1" value={zoom} onChange={e=>setZoom(+e.target.value)}/></label>
    {bonds.length>0 && <button onClick={()=>inspect({geometry:mol.geometry,index:0})}>Inspect bond orbitals</button>}</div>
    {inspection?.geometry===mol.geometry && <BondInspector geometry={mol.geometry} initialBond={inspection.index} onClose={()=>inspect(null)}/>}</>;
}
