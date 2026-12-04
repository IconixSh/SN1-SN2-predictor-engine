"use client";
import { useEffect, useRef, useState } from "react";

import Builder from "./builder";
import dynamic from "next/dynamic";
const AtomCamera = dynamic(() => import("./atom-camera"), {ssr:false});

const initial = {substrate:"CCBr", nucleophile:"Hydroxide", solvent:"DMSO", strength:"strong", temperature:"Normal"};
const options = {
  nucleophile:["Ammonia","Hydroxide","Cyanide","Chloride","Bromide","Iodide","Methanol","Ethanol","Water"],
  solvent:["Water","Methanol","Ethanol","Acetone","DMSO","Acetonitrile","Ether","Hexane"],
  strength:["auto","strong","weak"], temperature:["Low","Normal","High"]
};
const colors = {C:"#364452", H:"#b9c3c8", O:"#d9544e", N:"#397ec1", Cl:"#49883e", Br:"#a45238", I:"#8a64af", F:"#49883e"};

function Model({frame,radii,clouds,contacts,onPick}) {
  const [angle,rotate] = useState([.55,-.2]);
  const pointer = useRef(null);
  const [atoms, coords, bonds, partial, near] = frame;
  const center = [0,1,2].map(k=>coords.reduce((s,p)=>s+p[k],0)/coords.length);
  const radius = Math.max(1,...coords.map(p=>Math.hypot(...p.map((v,k)=>v-center[k]))));
  const scale = 127/radius;
  const [yaw,pitch] = angle;
  const points = coords.map(p=>{
    const [x,y,z]=p.map((v,k)=>v-center[k]);
    const depth=z*Math.cos(yaw)-x*Math.sin(yaw);
    return [260+scale*(x*Math.cos(yaw)+z*Math.sin(yaw)),150-scale*(y*Math.cos(pitch)-depth*Math.sin(pitch)),y*Math.sin(pitch)+depth*Math.cos(pitch)];
  });
  const order = atoms.map((_,i)=>i).sort((a,b)=>points[a][2]-points[b][2]);
  const line=([a,b],i,color,width,dash)=> <line key={i} x1={points[a][0]} y1={points[a][1]} x2={points[b][0]} y2={points[b][1]} stroke={color} strokeWidth={width} strokeDasharray={dash}/>;
  return <svg viewBox="0 0 520 300" className="space" aria-label="3D reaction model. Drag or use arrow keys to rotate." tabIndex={0}
    onKeyDown={e=>{if(e.key.startsWith("Arrow")){e.preventDefault();rotate(([x,y])=>[x+({ArrowLeft:-.12,ArrowRight:.12}[e.key]||0),y+({ArrowUp:-.12,ArrowDown:.12}[e.key]||0)]);}}}
    onPointerDown={e=>{
      if(e.button!==0 || !e.isPrimary){pointer.current=null;return;}
      pointer.current={x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,atom:e.target.closest("[data-atom]")?.dataset.atom,drag:false};
      e.currentTarget.setPointerCapture(e.pointerId);
    }}
    onPointerUp={()=>{const g=pointer.current;pointer.current=null;if(g && !g.drag && g.atom!==undefined)onPick(Number(g.atom));}}
    onLostPointerCapture={()=>pointer.current=null}
    onPointerMove={e=>{const g=pointer.current;if(!g)return;
      if(Math.hypot(e.clientX-g.startX,e.clientY-g.startY)>4)g.drag=true;
      if(g.drag){const dx=e.clientX-g.x,dy=e.clientY-g.y;rotate(([a,b])=>[a+dx/90,b+dy/90]);g.x=e.clientX;g.y=e.clientY;}
    }}>
    {clouds && order.map(i=><circle key={i} cx={points[i][0]} cy={points[i][1]} r={scale*radii[i]} fill="#7ebad1" fillOpacity=".14" stroke="#88bacc" strokeOpacity=".36"/>)}
    <g>{bonds.map((b,i)=>line(b,i,"#74848a",3))}</g>
    <g>{partial.map((b,i)=>line(b,i,"#a66d2f",1+3*b[2],"5 3"))}</g>
    {contacts && <g>{near.map((b,i)=>line(b,i,"#cd3838",2,"3 3"))}</g>}
    {order.map(i=><g key={i} data-atom={i} style={{cursor:"pointer"}}><circle cx={points[i][0]} cy={points[i][1]} r={atoms[i]==="H"?4:10} fill={colors[atoms[i].replace(/[+-]/g,"")]||"#555"}/>{atoms[i]!=="H"&&<text x={points[i][0]} y={points[i][1]+4} textAnchor="middle" fontSize="11" fill="white">{atoms[i]}</text>}</g>)}
  </svg>;
}

function Results({result}){
  const [index,select]=useState(0), [view,setView]=useState("3D"), [t,seek]=useState(0), [playing,play]=useState(false);
  const [clouds,setClouds]=useState(true),[contacts,setContacts]=useState(true);
  const row=result.rows[index], frame=row?.frames[t];
  useEffect(()=>{
    if(!playing)return;
    const timer=setInterval(()=>seek(v=>Math.min(100,v+1)),80);
    return ()=>clearInterval(timer);
  },[playing]);
  useEffect(()=>{if(t===100)play(false)},[t]);
  const dialog = useRef(null);
  const [immersive,setImmersive] = useState(false);
  const [initialEye,setInitialEye]=useState(-1);
  function openCamera(atom=-1){
    setInitialEye(atom);
    const panel=dialog.current;
    panel.showModal();
    setImmersive(true);
    // Dialogs cannot themselves be fullscreen elements. Put the document
    // into fullscreen, then raise the modal above the fullscreen layer.
    document.documentElement.requestFullscreen?.().then(()=>{
      if(panel.open){panel.close();panel.showModal();}
      else if(document.fullscreenElement)document.exitFullscreen().catch(()=>{});
    }).catch(()=>{});
  }
  function closeCamera(){
    if(document.fullscreenElement)document.exitFullscreen().catch(()=>{});
    dialog.current?.close();
    setImmersive(false);
    play(false);
  }
  useEffect(()=>{
    const panel=dialog.current;
    if(!immersive || !panel)return;
    const onFullscreen=()=>{if(!document.fullscreenElement)closeCamera()};
    document.addEventListener("fullscreenchange",onFullscreen);
    return ()=>document.removeEventListener("fullscreenchange",onFullscreen);
  },[immersive]);
  function togglePlayback(){
    if(!immersive)openCamera();
    if(t===100)seek(0);
    play(!playing);
  }
  const structures = row && <div className="pair">{[[result.reactant,"Reactant"],[row.image,"Product"]].map(([src,label])=><figure key={label}><img src={src} alt={label+" bond-line structure"}/><figcaption>{label}</figcaption></figure>)}</div>;
  const controls = <>
    <div className="timeline"><button onClick={togglePlayback}>{playing?"Pause":"Play"}</button><input aria-label="Mechanism timeline" type="range" min="0" max="100" value={t} onChange={e=>{play(false);seek(Number(e.target.value))}}/><output>{t}%</output></div>
    <div className="checks"><label><input type="checkbox" checked={clouds} onChange={e=>setClouds(e.target.checked)}/> Electron clouds</label><label><input type="checkbox" checked={contacts} onChange={e=>setContacts(e.target.checked)}/> Close contacts</label></div>
  </>;
  return <><div className="scores">{Object.entries(result.scores).map(([name,score])=><div key={name}><small>{name} score</small><strong>{score}%</strong></div>)}</div>
    <p>{result.context.split("Mechanism scores:")[0]}</p>
    {row ? <><label>Predicted pathway<select value={index} onChange={e=>{select(Number(e.target.value));seek(0);play(false)}}>{result.rows.map((r,i)=><option key={i} value={i}>{r.path} · {r.percent}%</option>)}</select></label>
    <div className="toolbar"><h2>Molecular view</h2><div>{["2D","3D"].map(v=><button key={v} type="button" aria-pressed={view===v} onClick={()=>{setView(v);play(false)}}>{v}</button>)}</div></div>
    {view==="2D"?structures:frame?<><Model onPick={openCamera} frame={frame} radii={row.radii} clouds={clouds} contacts={contacts}/>
    {controls}
    <button onClick={()=>openCamera()}>Explore fullscreen</button>
    <dialog ref={dialog} className="cinema" onCancel={closeCamera} aria-label="Fullscreen mechanism viewer">
      {immersive && <div className="cinemaLayout">
        <div className="toolbar"><h2>{row.path}</h2><button onClick={closeCamera}>Exit fullscreen</button></div>
        <AtomCamera initialEye={initialEye} row={row} t={t} clouds={clouds} contacts={contacts}/>
        {controls}<p>{frame[5]}</p>
      </div>}
    </dialog>
    <p>{frame[5]}</p><small>Drag to rotate. Blue halos represent approximate cloud extent. Red lines indicate possible steric repulsion. Time is illustrative.</small></>:<>{structures}<p>3D coordinates are unavailable for this pathway. Its reactant and product are shown in 2D.</p></>}
    <footer><code>{row.smiles}</code><a href={row.image} download="product.svg">Save product image</a><a download="predictions.csv" href={"data:text/csv;charset=utf-8,"+encodeURIComponent("pathway,product_smiles,probability\n"+result.rows.map(r=>[r.path,r.smiles,r.percent].join(",")).join("\n"))}>Export CSV</a></footer></>:<p>No products predicted for these inputs.</p>}</>;
}

export default function Page(){
  const [form,setForm]=useState(initial),[result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const [mode,setMode]=useState("Predictor");
  function fromBuilder(substrate,reaction){
    setForm({...form,substrate,reaction}); setError("");setResult(null);setMode("Predictor");
  }
  async function predict(e){
    e.preventDefault();setBusy(true);setError("");setResult(null);
    try{const response=await fetch("/api/predict",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(form)});
      const data=await response.json();if(!response.ok)throw Error(data.error||"Prediction failed.");setResult(data);
    }catch(e){setError(e.message)}finally{setBusy(false)}
  }
  const bromoethane=["ccbr","bromoethane"].includes(form.substrate.trim().toLowerCase());
  return <main><header className="masthead"><strong>Reaction Pathway Predictor</strong>
    <nav className="workModes" aria-label="Workspace">{["Predictor","Molecule builder"].map(v=><button key={v} aria-pressed={mode===v} onClick={()=>setMode(v)}>{v}</button>)}</nav></header>
  <h1>{mode==="Predictor"?"Reaction notebook":"Molecule builder"}</h1>
  <div hidden={mode!=="Molecule builder"}><Builder useMolecule={fromBuilder}/></div><div hidden={mode!=="Predictor"}><div className="grid"><form onSubmit={predict}><h2>Reaction conditions</h2><label>Substrate <small>IUPAC name or SMILES</small><input required maxLength={160} value={form.substrate} onChange={e=>setForm({...form,substrate:e.target.value})}/></label>
  <label>Reaction<select value={form.reaction||"Compare pathways"} onChange={e=>setForm({...form,reaction:e.target.value})}>{["Compare pathways","SN1","SN2"].map(v=><option key={v}>{v}</option>)}</select></label>
  {Object.entries(options).map(([key,values])=><label key={key}>{key==="strength"?"Nucleophile strength":key}<select value={form[key]} onChange={e=>setForm({...form,[key]:e.target.value})}>{values.map(v=><option key={v}>{v}</option>)}</select></label>)}
  <button className="primary" disabled={busy}>{busy?"Predicting…":"Predict reaction →"}</button></form>
  <section className="analysis" aria-busy={busy}><h2>{result?"Reaction analysis":"Reaction scheme"}</h2>{error?<p role="alert">{error}</p>:result?<Results result={result}/>:<><div className="scheme">
      <figure>{bromoethane?<img src="/bromoethane.svg" alt="Bromoethane bond-line structure"/>:<code>{form.substrate||"—"}</code>}<figcaption>{bromoethane?"Bromoethane":"Substrate"}</figcaption></figure>
      <div className="reactionArrow"><span>{form.nucleophile}</span><i aria-hidden="true"/><small>{form.solvent}</small></div>
      <span className="pendingProduct">Product</span></div>
      <p role="status" className="schemeNote">{busy?"Generating structures and mechanism frames…":"Run the prediction to see products and explore the attack in 3D."}</p></>}</section></div></div></main>;
}
