"use client";
import {useEffect, useRef, useState} from "react";
import {createOpticsScene} from "./optics-scene";
import dynamic from "next/dynamic";
const BondInspector=dynamic(()=>import("./bond-inspector"),{ssr:false});

export default function StereoDemo() {
  const host=useRef(null), scene=useRef(null);
  const [conformer,setConformer]=useState("cis"), [angle,setAngle]=useState(0);
  const [close,setClose]=useState(false), [playing,setPlaying]=useState(false);
  const [inspection,inspect]=useState(null);
  useEffect(()=>{
    scene.current=createOpticsScene(host.current,inspect);
    setPlaying(!window.matchMedia("(prefers-reduced-motion: reduce)").matches);
    return ()=>{scene.current.dispose();scene.current=null;};
  },[]);
  useEffect(()=>scene.current.conformer(conformer),[conformer]);
  useEffect(()=>scene.current.analyzer(angle),[angle]);
  useEffect(()=>scene.current.focus(close),[close]);
  useEffect(()=>scene.current.play(playing),[playing]);
  const intensity=Math.round(100*Math.cos(angle*Math.PI/180)**2);
  return <section className="opticsLab" aria-label="Methyl formate polarimetry demo">
    <div className="opticsStage">
      <h2>Methyl formate in polarized light</h2>
      <div className="opticsViewport">
        <div ref={host} className="opticsScene" role="img" aria-label={close?
          "Rotatable ball-and-stick model of "+conformer+" methyl formate":
          "3D optical bench with a light source, polarizer, sample cell, rotating analyzer and projection screen"}/>
        <div className="opticsZoom">
          <button aria-label="Zoom in" onClick={()=>scene.current.zoom(.8)}>+</button>
          <button aria-label="Zoom out" onClick={()=>scene.current.zoom(1.25)}>−</button>
        </div>
      </div>
      <div className="opticsActions">
        <button onClick={()=>setClose(!close)}>{close?"Return to optical bench":"Inspect molecule"}</button>
        {close && <button onClick={()=>inspect({index:0,geometry:scene.current.geometry()})}>Inspect bond orbitals</button>}
        {!close && <button onClick={()=>setPlaying(!playing)}>{playing?"Pause light":"Play light"}</button>}
        <small>Drag to orbit · Scroll or pinch to zoom</small>
      </div>
      <p className="opticsLegend">{close?
        "Carbon is slate, oxygen is red and hydrogen is ivory. Click either stick of the carbonyl double bond to inspect its σ and π overlap.":
        "Lamp → polarizer → methyl formate solution → analyzer → screen. The gold wave traces the electric field. The molecule in the cell is enlarged."}</p>
      {inspection && <BondInspector geometry={inspection.geometry} initialBond={inspection.index} onClose={()=>inspect(null)}/>}
    </div>
    <div className="opticsControls">
      <fieldset><legend>Molecular conformation</legend>
        <div className="opticsActions">{["cis","trans"].map(c=><button key={c} aria-pressed={conformer===c}
          onClick={()=>setConformer(c)}>{c}</button>)}</div>
        <p>In the {conformer} conformer of HCOOCH₃, the carbonyl oxygen and methyl carbon lie on {conformer==="cis"?"the same side":"opposite sides"} of the ester C–O single bond. The O=C–O–C dihedral is {conformer==="cis"?"0":"180"}°.</p>
        <p>These conformers can interconvert. The lower-energy cis form predominates. Both are achiral, so an ordinary solution in an achiral solvent has an expected optical rotation of 0°.</p>
      </fieldset>
      <label htmlFor="analyzerAngle">Analyzer angle <output>{angle}°</output></label>
      <input id="analyzerAngle" type="range" min="0" max="90" value={angle} onChange={e=>setAngle(Number(e.target.value))}/>
      <div className="opticsReading"><span>Relative screen intensity</span><output>{intensity}%</output></div>
      <p>Turn the analyzer from parallel (0°) to crossed (90°). The spot fades in place as less light reaches the screen. Its ideal intensity follows cos² of the angle between the incoming polarization and the analyzer.</p>
      <details><summary>How would you measure optical rotation?</summary>
        <p>Find the darkest screen with a solvent blank. Insert the sample and turn the analyzer to find extinction again. The change in angle gives the sample’s rotation relative to the blank.</p>
        <p>Only a measurement establishes the observed rotation of a real sample. Record wavelength, temperature, solvent, concentration and cell length. A cis or trans label alone cannot give the sign or magnitude of a chiral sample’s rotation.</p>
        <p><a href="https://doi.org/10.1088/0004-637X/755/2/153">Methyl formate conformers</a> · <a href="https://goldbook.iupac.org/terms/view/O04303">IUPAC definition of optical activity</a></p>
      </details>
    </div>
  </section>;
}
