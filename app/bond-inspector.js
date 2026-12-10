"use client";
import {useEffect, useRef, useState} from "react";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";
import {SVGRenderer} from "three/addons/renderers/SVGRenderer.js";

const kinds={1:"Single",1.5:"Aromatic",2:"Double",3:"Triple"};
const symbols={1:"–",1.5:"∶",2:"=",3:"≡"};
const palette={C:0x464f58,H:0xdad6ca,N:0x295fa8,O:0xb4463e,F:0x509450,Cl:0x509450,Br:0x944f3c,I:0x805497};
function bondName(geometry,[a,b,order],index) {
  const entry=geometry.entries?.[index];
  const change=entry?.pi?"Forming π":entry?.sigmaChange>0?"Forming σ":entry?.sigmaChange<0?"Breaking σ":null;
  return (change??kinds[order])+" · "+geometry.symbols[a]+(a+1)+" "+(change?"·":symbols[order])+" "+geometry.symbols[b]+(b+1);
}
function sigmaOrbital(geometry,i){
  const atom=geometry.symbols[i],hybrid={SP:"sp",SP2:"sp²",SP3:"sp³"}[geometry.hybridization?.[i]];
  if(atom==="H")return "H 1s";
  return atom+" "+(["C","N","O"].includes(atom) && hybrid ? hybrid : "valence orbital");
}

function orbitalScene(host) {
  let renderer;
  try{renderer=new THREE.WebGLRenderer({antialias:true});renderer.setPixelRatio(Math.min(devicePixelRatio,2));}
  catch{renderer=new SVGRenderer();}
  host.appendChild(renderer.domElement);
  const scene=new THREE.Scene();
  scene.background=new THREE.Color(0xf5f3eb);
  scene.add(new THREE.HemisphereLight(0xffffff,0xb9b7a8,2));
  const lamp=new THREE.DirectionalLight(0xffffff,1.8);
  scene.add(lamp,lamp.target);
  const camera=new THREE.PerspectiveCamera(36,1,.01,200);
  const controls=new OrbitControls(camera,renderer.domElement);
  controls.enablePan=false;
  const sphere=new THREE.SphereGeometry(1,24,16);
  const stick=new THREE.CylinderGeometry(1,1,1,10);
  const materials=new Map();
  function paint(color,opacity=1){
    const key=color+'-'+opacity;
    if(materials.has(key))return materials.get(key);
    const m=new THREE.MeshPhongMaterial({color,transparent:opacity<1,opacity,depthWrite:opacity===1});
    materials.set(key,m);return m;
  }
  const support=paint(0x74827a);
  const phases=Array.from({length:3},()=>[0x008d9c,0xda7451].map(color=>new THREE.MeshPhongMaterial({
    color,transparent:true,opacity:.42,depthWrite:false
  })));
  const layers=[new THREE.Group(),new THREE.Group(),new THREE.Group()];
  const context=new THREE.Group();scene.add(context,...layers);
  const render=()=>renderer.render(scene,camera);
  let previousSpan=0,previousNormal=null,previousBond=null;
  function update(geometry,index){
    if(previousBond!==geometry.bonds[index]){
      previousBond=geometry.bonds[index];previousNormal=null;previousSpan=0;
    }
    context.clear();layers.forEach(layer=>layer.clear());
    const {positions,symbols:elements,bonds}=geometry;
    const [a,b,order]=bonds[index];
    const points=positions.map(p=>new THREE.Vector3(...p));
    const axis=points[b].clone().sub(points[a]).normalize();
    const separation=points[a].distanceTo(points[b]);
    const length=geometry.entries?.[index].length??separation;
    const strength=geometry.strengths?.[index]??{sigma:1,pi:1};
    const center=points[a].clone().lerp(points[b],.5);
    // Prefer a real substituent defining the local bond plane. At a linear
    // center the two perpendicular pi directions can be chosen freely.
    let normal=new THREE.Vector3();
    const nearby=new Set([a,b]);
    for(const [edge,[i,j]] of bonds.entries()){
      if(geometry.strengths?.[edge].sigma===0)continue;
      const end=(i===a||i===b)?i:(j===a||j===b)?j:null;
      if(end===null)continue;
      const other=end===i?j:i;
      nearby.add(other);
      const n=axis.clone().cross(points[other].clone().sub(points[end]).normalize());
      if(geometry.entries?.[index].pi && geometry.entries[edge].sigmaChange)continue;
      if(n.lengthSq()>normal.lengthSq())normal=n;
    }
    if(normal.lengthSq()<.03)normal=axis.clone().cross(Math.abs(axis.y)<.8?new THREE.Vector3(0,1,0):new THREE.Vector3(1,0,0));
    normal.normalize();
    if(previousNormal && previousNormal.dot(normal)<0)normal.negate();
    previousNormal=normal;
    const transverse=axis.clone().cross(normal).normalize();
    const aromatic=new Set();
    if(order===1.5){
      const pending=[a];
      while(pending.length){
        const i=pending.pop();
        if(aromatic.has(i))continue;
        aromatic.add(i);nearby.add(i);
        for(const [j,k,type] of bonds)if(type===1.5 && (i===j||i===k))pending.push(i===j?k:j);
      }
    }
    for(const i of nearby){
      const atom=new THREE.Mesh(sphere,paint(palette[elements[i]]??0x81726c));
      atom.position.copy(points[i]);atom.scale.setScalar(length*(i===a||i===b?.086:.052));
      context.add(atom);
    }
    for(const [edge,[i,j]] of bonds.entries()){
      if(geometry.strengths && geometry.strengths[edge].sigma<1)continue;
      if(!nearby.has(i)||!nearby.has(j))continue;
      const mesh=new THREE.Mesh(stick,support);
      const direction=points[j].clone().sub(points[i]);
      mesh.position.copy(points[i]).lerp(points[j],.5);mesh.scale.set(.018*length,direction.length(),.018*length);
      mesh.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),direction.normalize());context.add(mesh);
    }
    for(const [i,pair] of phases.entries()){
      const weight=i===0?strength.sigma:strength.pi;
      for(const material of pair)material.opacity=.42*Math.sqrt(weight);
    }
    function lobe(layer,position,x,y,z,radii,sign){
      const mesh=new THREE.Mesh(sphere,phases[layers.indexOf(layer)][sign]);
      mesh.position.copy(position);mesh.scale.fromArray(radii).multiplyScalar(length);
      mesh.quaternion.setFromRotationMatrix(new THREE.Matrix4().makeBasis(x,y,z));layer.add(mesh);
    }
    for(const [i,toward] of [[a,1],[b,-1]]){
      if(strength.sigma<=0)continue;
      const h=elements[i]==="H";
      // Use the separation for the inward tail and the trajectory weight
      // for shared extent and visibility. Keep a hydrogen 1s lobe spherical.
      const partner=elements[i===a?b:a];
      const reach=partner==="H"?separation/length-.57+.24*strength.sigma:separation/(2*length)+.17*strength.sigma;
      const radius=(reach+.09)/2;
      lobe(layers[0],points[i].clone().addScaledVector(axis,h?0:toward*(radius-.09)*length),
        axis,normal,transverse,h?[.57,.57,.57]:[radius,.22,.22],0);
    }
    function piPair(layer,up,side,atoms){
      for(const i of atoms)for(const sign of [0,1]){
        const p=points[i].clone().addScaledVector(up,(sign?-1:1)*.40*length);
        lobe(layer,p,axis,up,side,[.5*separation/length+.12*strength.pi,.40,order===1.5?.62:.30],sign);
      }
    }
    if(order>1 && strength.pi>0)piPair(layers[1],normal,transverse,order===1.5?aromatic:[a,b]);
    if(order===3)piPair(layers[2],transverse,normal.clone().negate(),[a,b]);
    lamp.position.copy(center).addScaledVector(transverse,5).addScaledVector(normal,3);
    lamp.target.position.copy(center);
    const span=Math.max(length,separation);
    if(previousSpan){
      camera.position.sub(controls.target).multiplyScalar(span/previousSpan).add(center);
    }else{
      const direction=transverse.clone().multiplyScalar(.90).addScaledVector(normal,.46).addScaledVector(axis,.14).normalize();
      camera.up.copy(normal);camera.position.copy(center).addScaledVector(direction,3.2*span);
    }
    controls.minDistance=.55*span;controls.maxDistance=16*span;
    controls.target.copy(center);previousSpan=span;controls.update();render();
  }
  controls.addEventListener("change",render);
  const resize=new ResizeObserver(()=>{
    if(!host.clientWidth||!host.clientHeight)return;
    camera.aspect=host.clientWidth/host.clientHeight;camera.updateProjectionMatrix();
    renderer.setSize(host.clientWidth,host.clientHeight);render();
  });
  resize.observe(host);
  return {
    update,
    show(visible){layers.forEach((group,i)=>group.visible=visible[i]);render();},
    zoom(factor){
      const offset=camera.position.clone().sub(controls.target);
      const distance=THREE.MathUtils.clamp(offset.length()*factor,controls.minDistance,controls.maxDistance);
      camera.position.copy(controls.target).addScaledVector(offset.normalize(),distance);controls.update();render();
    },
    dispose(){
      resize.disconnect();controls.dispose();sphere.dispose();stick.dispose();materials.forEach(m=>m.dispose());
      phases.flat().forEach(m=>m.dispose());
      renderer.dispose?.();renderer.domElement.remove();
    }
  };
}

export default function BondInspector({geometry,initialBond,onClose,timeline}){
  const [index,setIndex]=useState(initialBond),[visible,setVisible]=useState([true,true,true]);
  const panel=useRef(null),host=useRef(null),scene=useRef(null);
  const [a,b,order]=geometry.bonds[index];
  const piCount=order===3?2:order>1?1:0;
  const entry=geometry.entries?.[index], strength=geometry.strengths?.[index];
  const overlap=(value,change)=>value===0?"absent":value===1?"established":change<0?"breaking":"forming";
  useEffect(()=>{const dialog=panel.current;dialog.showModal();return ()=>dialog.close();},[]);
  useEffect(()=>{
    scene.current=orbitalScene(host.current);
    return ()=>{scene.current.dispose();scene.current=null;};
  },[]);
  useEffect(()=>{scene.current.update(geometry,index);},[geometry,index]);
  useEffect(()=>{scene.current.show(visible);},[visible]);
  return <dialog className="bondInspector" ref={panel} aria-label="Bond orbital inspector" onCancel={e=>{e.preventDefault();e.stopPropagation();onClose();}}>
    <div className="toolbar"><h2>Bond orbitals</h2><button onClick={onClose}>{timeline?"Back to reaction":"Back to molecule"}</button></div>
    <label>Inspect bond<select value={index} onChange={e=>{setIndex(+e.target.value);setVisible([true,true,true]);}}>
      {geometry.bonds.map((bond,i)=><option key={i} value={i}>{bondName(geometry,bond,i)}</option>)}</select></label>
    <div className="orbitalViewport"><div ref={host} className="orbitalCanvas" role="img" aria-label={bondName(geometry,geometry.bonds[index],index)+" orbital overlap"}/>
      <div className="opticsZoom"><button aria-label="Zoom in on bond" onClick={()=>scene.current.zoom(.8)}>+</button>
        <button aria-label="Zoom out from bond" onClick={()=>scene.current.zoom(1.25)}>−</button></div></div>
    <div className="orbitalLayers">{["σ overlap",order===1.5?"Ring π system":piCount===2?"π overlap 1":"π overlap","π overlap 2"].slice(0,piCount+1).map((label,i)=>
      <label key={i}><input type="checkbox" checked={visible[i]} onChange={()=>setVisible(v=>v.map((old,j)=>i===j?!old:old))}/>{label}</label>)}
      <small>Drag to orbit · Scroll or pinch to zoom</small></div>
    {timeline}
    {entry ? <p className="overlapState"><strong>σ overlap {overlap(strength.sigma,entry.sigmaChange)}</strong>
      {piCount>0 && <> · <strong>{order===1.5?"Ring π":piCount===2?"Both π overlaps":"π overlap"} {overlap(strength.pi,1)}</strong></>}
      <br/>{entry.pi?"The carbon–carbon σ bond stays in place as the p orbitals develop sideways overlap.":
      entry.sigmaChange?"Follow the changing head-on overlap between these two atoms as you scrub.":"This bond is retained through the reaction."}</p> :
    <p><strong>{geometry.symbols[a]}{symbols[order]}{geometry.symbols[b]}</strong> · The σ bond comes from head-on overlap ({sigmaOrbital(geometry,a)} with {sigmaOrbital(geometry,b)}) along the line joining the nuclei. {order===3?
      "Two independent pairs of p orbitals overlap sideways in perpendicular planes. Isolate each π overlap to see its orientation.":order===2?
      "One pair of p orbitals overlaps sideways. The lobes on opposite sides of the bond axis together form one π bond.":order===1.5?
      "Each aromatic atom contributes a p orbital to a shared π system. Follow the overlap around the ring.":"A formal single bond has one σ bond."}
      {order===1 && geometry.conjugatedBonds?.includes(index) && " This bond also participates in conjugation with neighboring orbitals."}</p>}
    <small>Translucent shapes show idealized bonding lobes. Teal and rust mark opposite orbital phases. Overlapping lobes of matching phase reinforce one another. The shapes are schematic and do not measure electron density.</small>
  </dialog>;
}
