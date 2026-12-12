"use client";
import {useState} from "react";

export default function StereoCompare({values,change,build}){
  const [result,setResult]=useState(null),[busy,setBusy]=useState(false);
  async function check(e){
    e.preventDefault();setBusy(true);setResult(null);
    try{
      const response=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(values)});
      setResult(await response.json());
    }catch{setResult({error:"The comparison service is unavailable."});}
    finally{setBusy(false);}
  }
  return <section><h2>Enantiomer comparison</h2><form onSubmit={check}><fieldset disabled={busy}>
    {["a","b"].map(k=><div key={k}><label>Molecule {k.toUpperCase()}{k==="b"?" (optional)":""}<input required={k==="a"} maxLength={160}
      placeholder="IUPAC name or isomeric SMILES" value={values[k]} onChange={e=>{setResult(null);change(k,e.target.value);}}/></label>
      <button type="button" onClick={()=>build(k)}>Build molecule {k.toUpperCase()}</button></div>)}
    <button>{busy?"Comparing…":"Compare or find mirror image"}</button>
    <button type="button" onClick={()=>{change("a","C[C@H](O)CC");change("b","C[C@@H](O)CC");setResult(null);}}>Try opposite configurations of butan-2-ol</button>
    </fieldset></form>
    {result?.error && <p role="alert">{result.error}</p>}
    {result?.reason && <><p role="status"><strong>{result.reason}</strong></p>
      <div className="routeStructures">{["a","b"].map(k=>result[k] && <figure key={k}><img src={result[k].image} alt={"Structure "+k.toUpperCase()}/>
        <figcaption>{k.toUpperCase()} · {result[k].centers.join(", ")||"No tetrahedral centres"}</figcaption></figure>)}
        {!result.b && result.a.mirror && <figure><img src={result.a.mirrorImage} alt="Mirror image of molecule A"/><figcaption>Mirror of A</figcaption></figure>}</div>
      {["a","b"].map(k=>result[k]?.choices.length>0 && <div key={k}><p>Possible configurations for {k.toUpperCase()} (up to eight)</p>
        {result[k].choices.map(s=><button key={s} onClick={()=>{change(k,s);setResult(null);}}>{s}</button>)}</div>)}
      {!result.b && result.a.mirror && result.a.mirror!==result.a.smiles && <button onClick={()=>{change("b",result.a.mirror);setResult(null);}}>Use mirror image as B</button>}
    </>}
    <small>Scope: tetrahedral stereochemistry and alkene geometry. Axial, helical and conformational chirality require separate analysis.</small>
  </section>;
}
