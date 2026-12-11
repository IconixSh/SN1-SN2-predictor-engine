"use client";
import {useEffect,useRef,useState} from "react";
import catalog from "../route_rules.json";
import Resonance from "./resonance";
import ChemicalLibrary from "./chemical-library";

async function post(path,body,signal){
  const response=await fetch(path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body),signal});
  const result=await response.json();
  if(!response.ok)throw Error(result.error||"The server could not complete the request.");
  return result;
}

function BondAnimation({model}){
  const [t,seek]=useState(0),[playing,play]=useState(false);
  useEffect(()=>{
    if(!playing)return;
    if(t>=100){play(false);return;}
    const timer=setTimeout(()=>seek(t+1),35);
    return ()=>clearTimeout(timer);
  },[t,playing]);
  const f=t/100,{start,end,symbols,before,after}=model;
  const positions=start.map((a,i)=>{
    const b=end[i];return !a?b:!b?a:a.map((v,k)=>v*(1-f)+b[k]*f);
  });
  const allPoints=[...start,...end].filter(Boolean);
  const bounds=[0,1].map(k=>[Math.min(...allPoints.map(p=>p[k])),Math.max(...allPoints.map(p=>p[k]))]);
  const [[xmin,xmax],[ymin,ymax]]=bounds;
  const scale=Math.min(54,460/Math.max(1,xmax-xmin),210/Math.max(1,ymax-ymin));
  const pts=positions.map(([x,y])=>[250+(x-(xmin+xmax)/2)*scale,125-(y-(ymin+ymax)/2)*scale]);
  const edges=new Map();
  for(const [key,list] of [["before",before],["after",after]]){
    for(const [a,b,n] of list){
      const id=[Math.min(a,b),Math.max(a,b)].join("-");
      const edge=edges.get(id)??{a,b,before:0,after:0};edge[key]=n;edges.set(id,edge);
    }
  }
  return <div className="routeAnimation">
    <svg role="img" aria-label="Animated heavy-atom bond changes" viewBox="0 0 500 250">
      {Array.from(edges,([id,{a,b,before:n,after:m}])=>{
        const [x,y]=pts[a],[u,v]=pts[b],len=Math.hypot(u-x,v-y)||1;
        const total=Math.ceil(Math.max(n,m));
        return <g key={id}>{Array.from({length:total},(_,i)=>{
          const old=Math.min(1,Math.max(0,n-i)),next=Math.min(1,Math.max(0,m-i));
          const offset=i*4,dx=(v-y)*offset/len,dy=(x-u)*offset/len;
          return <line key={i} x1={x+dx} y1={y+dy} x2={u+dx} y2={v+dy}
            stroke={old===next?"#546560":next>old?"#167762":"#b55735"} strokeWidth="2.8"
            strokeDasharray={old!==next && f>0 && f<1?"6 3":undefined} opacity={old*(1-f)+next*f}/>;
        })}</g>;
      })}
      {pts.map(([x,y],i)=><g key={i} opacity={!start[i]?f:!end[i]?1-f:1}>
        <circle cx={x} cy={y} r="8" fill="#faf8ee"/><text x={x} y={y+4} textAnchor="middle" fontSize="12">{symbols[i]}</text></g>)}
    </svg>
    <div className="timeline"><button onClick={()=>{if(t===100)seek(0);play(!playing);}}>{playing?"Pause":"Play bond changes"}</button>
      <input type="range" aria-label="Step animation timeline" min="0" max="100" value={t} onChange={e=>{play(false);seek(+e.target.value);}}/><output>{t}%</output></div>
    <small>Green bonds form and rust bonds break. This schematic follows the main organic product. Hydrogen transfers, byproducts and elementary intermediates are omitted.</small>
  </div>;
}

function RouteStep({step,number,MechanismViewer}){
  const [expanded,expand]=useState(false),[full,setFull]=useState(null),[error,setError]=useState(""),[loading,setLoading]=useState(false);
  const active=useRef(null);
  useEffect(()=>()=>active.current?.abort(),[]);
  async function mechanism(){
    setLoading(true);setError("");
    const controller=new AbortController();active.current=controller;
    try{
      const result=await post("/api/predict",{substrate:step.reactant,reaction:step.mechanism,nucleophile:"Hydroxide",
        solvent:step.mechanism==="E2"?"Ethanol":"Water",strength:"strong",temperature:step.mechanism==="E2"?"High":"Normal"},controller.signal);
      const row=result.rows.find(r=>r.smiles===step.product && r.family===step.mechanism && r.frames.length);
      if(!row){throw Error("A 3D trajectory for this exact product is unavailable. The bond-change animation is available above.");}
      setFull({...result,rows:[{...row,percent:null}],scores:{},explanations:{},context:"",uncertainties:result.uncertainties});
    }catch(e){if(!controller.signal.aborted)setError(e.message);}
    finally{if(!controller.signal.aborted)setLoading(false);}
  }
  return <li><h3>{number}. {step.title}</h3><small>{step.evidence??(step.reference?"Reported":"Predicted")}</small><p><b>{step.reagent}</b> → {step.name}</p>
    {step.ordUrl && <a href={step.ordUrl}>View experimental ORD record</a>}
    {step.precedent && <a href={step.precedent}>View dehydration precedent</a>}
    {step.reference && <p>Reported preparation · <a href={step.reference}>ChemSynthesis record</a> · <a href={step.publication}>Original publication</a></p>}
    <div className="routeStructures">{step.structures.map((src,i)=><figure key={i}><img src={src} alt={"Input "+(i+1)}/><figcaption>{step.inputSmiles[i]}</figcaption></figure>)}
      <span aria-hidden="true">→</span><figure><img src={step.image} alt="Step product"/><figcaption>{step.product}</figcaption></figure></div>
    {step.hasBenzene && <Resonance/>}
    {step.animation && <button aria-expanded={expanded} onClick={()=>expand(!expanded)}>{expanded?"Hide bond changes":"Animate this step"}</button>}
    {expanded && <BondAnimation model={step.animation}/>}
    {step.mechanism && !full && <button disabled={loading} onClick={mechanism}>{loading?"Preparing 3D…":"Show 3D "+step.mechanism+" mechanism"}</button>}
    {error && <p role="alert">{error}</p>}
    {full && <div className="routeMechanism"><button onClick={()=>setFull(null)}>Close 3D mechanism</button><MechanismViewer result={full}/></div>}
  </li>;
}

export default function RoutePlanner({MechanismViewer}){
  const [form,setForm]=useState({mode:"retro",reactant:"",target:"ethanoic acid",partner:"",depth:4});
  const [result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const active=useRef(null);
  useEffect(()=>()=>active.current?.abort(),[]);
  function change(key,value){setForm(prev=>({...prev,[key]:value}));setError("");setResult(null);}
  async function submit(e){
    e.preventDefault();setBusy(true);setResult(null);setError("");
    const controller=new AbortController();active.current=controller;
    try{setResult(await post("/api/plan",form,controller.signal));}
    catch(e){if(!controller.signal.aborted)setError(e.message);}
    finally{if(!controller.signal.aborted)setBusy(false);}
  }
  return <div className="grid routePlanner"><form onSubmit={submit}><fieldset disabled={busy}>
    <legend>Route conditions</legend>
    <label>Planner<select value={form.mode} onChange={e=>change("mode",e.target.value)}><option value="retro">ORD → AiZynthFinder</option><option value="forward">Forward reagent library</option></select></label>
    {[["target","Target product"],["reactant",form.mode==="retro"?"Required starting material (optional)":"Starting material"],...(form.mode==="retro"?[]:[["partner","Coupling partner (optional)"]])].map(([key,label])=>
      <label key={key}>{label}<input placeholder="IUPAC name or SMILES" maxLength={160} required={key==="target" || key==="reactant" && form.mode==="forward"} value={form[key]} onChange={e=>change(key,e.target.value)}/></label>)}
    <label>Maximum steps<select value={form.depth} onChange={e=>change("depth",+e.target.value)}>{[1,2,3,4,5,6].map(n=><option key={n}>{n}</option>)}</select></label>
    <fieldset><legend>Reagent library</legend>
      {form.mode==="forward" && <p>{form.reagents===undefined?"The planner can choose any modeled library condition.":"Selected reagents: "+[...form.reagents.map(id=>catalog.find(g=>g.id===id).reagent),form.libraryReagent?.name].filter(Boolean).join(", ")}</p>}
      {form.mode==="forward" && form.reagents!==undefined && <button type="button" onClick={()=>{setForm({...form,reagents:undefined,libraryReagent:undefined});setResult(null);setError("");}}>Use full library</button>}
      <ChemicalLibrary actions={entry=><div className="libraryActions">
        {form.mode==="forward" && entry.rules.map(id=><button type="button" key={id} disabled={form.reagents?.includes(id)}
          onClick={()=>change("reagents",[...(form.reagents??[]),id])}>Use {catalog.find(g=>g.id===id).reagent}</button>)}
        {form.mode==="forward" && entry.donor && <button type="button" onClick={()=>{setForm({...form,reagents:form.reagents??[],libraryReagent:{name:entry.name,smiles:entry.smiles}});setResult(null);setError("");}}>Use as substitution reagent</button>}
        {entry.smiles && [["reactant","Starting material"],["target","Target product"],["partner","Coupling partner"]].filter(([key])=>key!=="partner" || form.mode==="forward").map(([key,label])=>
          <button type="button" key={key} onClick={()=>change(key,entry.smiles)}>Use as {label.toLowerCase()}</button>)}
      </div>}/></fieldset>
    <button className="primary">{busy?"Searching…":"Find route"}</button>
  </fieldset></form>
  <section className="analysis" aria-busy={busy}><h2>Reaction sequence</h2>
    {error && <p role="alert">{error}</p>}
    {!result && !error && <p>{busy?"Checking reachable intermediates…":"Enter your target. Add a starting material to require its use."}</p>}
    {result?.message && <p role="status">{result.message}</p>}
    {result?.targetLiterature && <p><a href={result.targetLiterature.url} target="_blank" rel="noreferrer">
      {result.targetLiterature.matched?"Target compound in ChemSynthesis":"Look up the target in ChemSynthesis"}</a>
      {!result.targetLiterature.matched && <> · Target InChIKey <code>{result.targetLiterature.key}</code></>}</p>}
    {!!result?.steps.length && <><p>{result.steps.length}-step route.</p>
      <ol className="routeSteps">{result.steps.map((step,i)=><RouteStep key={i} step={step} number={i+1} MechanismViewer={MechanismViewer}/>)}</ol></>}
    {form.mode==="forward" && <small>The search matches functional groups and exact target graphs, including specified stereochemistry. Site selectivity, reagent compatibility, yields and experimental feasibility require review. A partner can supply the second reactant for esterification or Suzuki coupling.</small>}
  </section></div>;
}
