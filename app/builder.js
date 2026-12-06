"use client";
import {useEffect, useRef, useState} from "react";

const elements=["C","N","O","S","P","F","Cl","Br","I"];
const groups=["Methyl","Ethyl","Hydroxyl","Amino","Carboxyl","Formyl","Cyano","Methoxy","Phenyl","Thiol"];

async function request(actions,lookup=false,signal){
  const response=await fetch("/api/build-molecule",{method:"POST",headers:{"Content-Type":"application/json"},
    body:JSON.stringify({actions,lookup}),signal});
  const data=await response.json();
  if(!response.ok)throw Error(data.error || "Could not edit the molecule.");
  return data;
}

export default function Builder({useMolecule}){
  const [actions,history]=useState([]),[mol,setMol]=useState(null),[anchor,select]=useState(0);
  const [item,setItem]=useState("C"),[order,setOrder]=useState(1),[other,setOther]=useState(0);
  const [busy,setBusy]=useState(true),[error,setError]=useState(""),[name,setName]=useState("");
  const [reaction,setReaction]=useState("Compare pathways");
  const lock=useRef(false);
  useEffect(()=>{
    const controller=new AbortController();
    request([],false,controller.signal).then(setMol).catch(e=>{if(!controller.signal.aborted)setError(e.message)})
      .finally(()=>{if(!controller.signal.aborted)setBusy(false)});
    return ()=>controller.abort();
  },[]);
  useEffect(()=>{
    if(!mol)return;
    const controller=new AbortController();
    setName("Looking up name…");
    request(actions,true,controller.signal).then(data=>setName(data.name || "Name unavailable from the naming services."))
      .catch(()=>{if(!controller.signal.aborted)setName("Name lookup unavailable.")});
    return ()=>controller.abort();
  },[mol,actions]);
  async function apply(next){
    if(lock.current)return;
    lock.current=true;setBusy(true);setError("");
    try{
      const value=await request(next);
      setMol(value);history(next);select(value.selected);setOther(value.selected===0?1:0);
    }catch(e){setError(e.message)}finally{lock.current=false;setBusy(false)}
  }
  const atomOptions=mol?.atoms.map((a,i)=><option key={i} value={i}>{a.symbol} {i+1}</option>);
  return <section className="builder"><h2>Structure</h2>
    <p>Select an atom in the drawing, then attach an element or functional group. Hydrogens fill unused valences automatically.</p>
    <div className="builderLayout"><div className="drawingArea">{mol && <svg viewBox="0 0 540 270" className="structure" aria-label="Editable molecular structure">
      <image href={mol.image} width="540" height="270"/>
      {mol.atoms.map(({x,y,symbol},i)=><g key={i} onClick={()=>select(i)} style={{cursor:"pointer"}}>
        <title>{symbol} {i+1}</title><circle cx={x} cy={y} r="14" fill={anchor===i?"#74ac8a40":"transparent"} stroke={anchor===i?"#236444":"none"}/>
        <text x={x+10} y={y-10} fontSize="11" fill="#24634d">{i+1}</text>
      </g>)}</svg>}</div><div className="builderControls">
    <fieldset disabled={busy||!mol}><div className="editorFields">
      <label>Attachment site<select value={anchor} onChange={e=>select(+e.target.value)}>{atomOptions}</select></label>
      <label>Atom or group<select value={item} onChange={e=>setItem(e.target.value)}>
        <optgroup label="Elements">{elements.map(v=><option key={v}>{v}</option>)}</optgroup>
        <optgroup label="Functional groups and fragments">{groups.map(v=><option key={v}>{v}</option>)}</optgroup></select></label>
      <label>Bond<select value={order} onChange={e=>setOrder(+e.target.value)}>{["Single","Double","Triple"].map((s,i)=><option key={s} value={i+1}>{s}</option>)}</select></label>
      <button onClick={()=>apply([...actions,{anchor,item,order}])}>Attach {item}</button>
      <button disabled={!actions.length} onClick={()=>apply(actions.slice(0,-1))}>Undo</button>
    </div>
    {mol?.atoms.length>2 && <details><summary>Close a ring</summary><label>Bond attachment site to<select value={other} onChange={e=>setOther(+e.target.value)}>{atomOptions}</select></label>
      <button onClick={()=>apply([...actions,{anchor,other,order}])}>Connect existing atoms</button></details>}
    </fieldset>
    {error && <p role="alert">{error}</p>}
    {mol && <><p><b>IUPAC name</b> <span role="status">{name}</span></p><p><b>SMILES</b> <code>{mol.smiles}</code></p>
      <label>Reaction<select value={reaction} onChange={e=>setReaction(e.target.value)}>
        <option>Compare pathways</option><option>SN1</option><option>SN2</option><option>E1</option><option>E2</option></select></label>
      <button className="primary" disabled={busy} onClick={()=>useMolecule(mol.smiles,reaction)}>Use molecule in reaction conditions</button></>}
  </div></div></section>;
}
