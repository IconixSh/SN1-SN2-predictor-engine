"use client";
import {useEffect, useRef, useState} from "react";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";
import {SVGRenderer} from "three/addons/renderers/SVGRenderer.js";

const kinds={1:"Single",1.5:"Aromatic",2:"Double",3:"Triple"};
const symbols={1:"–",1.5:"∶",2:"=",3:"≡"};
const palette={C:0x464f58,H:0xdad6ca,N:0x295fa8,O:0xb4463e,F:0x509450,Cl:0x509450,Br:0x944f3c,I:0x805497};
function bondName(geometry,[a,b,order]) {
  return kinds[order]+" · "+geometry.symbols[a]+(a+1)+" "+symbols[order]+" "+geometry.symbols[b]+(b+1);
}
function sigmaOrbital(geometry,i){
  const atom=geometry.symbols[i],hybrid={SP:"sp",SP2:"sp²",SP3:"sp³"}[geometry.hybridization?.[i]];
  if(atom==="H")return "H 1s";
  return atom+" "+(["C","N","O"].includes(atom) && hybrid ? hybrid : "valence orbital");
}

function orbitalScene(host,geometry,index) {
  const {positions,symbols:elements,bonds}=geometry;
  const [a,b,order]=bonds[index];
  const points=positions.map(p=>new THREE.Vector3(...p));
  const axis=points[b].clone().sub(points[a]).normalize();
  const length=points[a].distanceTo(points[b]);
  const center=points[a].clone().lerp(points[b],.5);
  // Prefer a real substituent defining the local bond plane. At a linear
  // center the two perpendicular pi directions can be chosen freely.
  let normal=new THREE.Vector3();
  const nearby=new Set([a,b]);
  for(const [i,j] of bonds){
    const end=(i===a||i===b)?i:(j===a||j===b)?j:null;
    if(end===null)continue;
    const other=end===i?j:i;
    nearby.add(other);
    const n=axis.clone().cross(points[other].clone().sub(points[end]).normalize());
    if(n.lengthSq()>normal.lengthSq())normal=n;
  }
  if(normal.lengthSq()<.03)normal=axis.clone().cross(Math.abs(axis.y)<.8?new THREE.Vector3(0,1,0):new THREE.Vector3(1,0,0));
  normal.normalize();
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
  let renderer;
  try{renderer=new THREE.WebGLRenderer({antialias:true});renderer.setPixelRatio(Math.min(devicePixelRatio,2));}
  catch{renderer=new SVGRenderer();}
  host.appendChild(renderer.domElement);
  const scene=new THREE.Scene();
  scene.background=new THREE.Color(0xf5f3eb);
  scene.add(new THREE.HemisphereLight(0xffffff,0xb9b7a8,2));
  const lamp=new THREE.DirectionalLight(0xffffff,1.8);
  lamp.position.copy(center).addScaledVector(transverse,5).addScaledVector(normal,3);scene.add(lamp);
  lamp.target.position.copy(center);scene.add(lamp.target);
  const camera=new THREE.PerspectiveCamera(36,1,.01,200);
  const controls=new OrbitControls(camera,renderer.domElement);
  controls.enablePan=false;controls.target.copy(center);
  controls.minDistance=.55*length;controls.maxDistance=16*length;
  const sphere=new THREE.SphereGeometry(1,24,16);
  const stick=new THREE.CylinderGeometry(1,1,1,10);
  const materials=[];
  function paint(color,opacity=1){
    const m=new THREE.MeshPhongMaterial({color,transparent:opacity<1,opacity,depthWrite:opacity===1});
    materials.push(m);return m;
  }
  const support=paint(0x74827a), phase=[paint(0x008d9c,.42),paint(0xda7451,.42)];
  const layers=[new THREE.Group(),new THREE.Group(),new THREE.Group()];
  scene.add(...layers);
  for(const i of nearby){
    const atom=new THREE.Mesh(sphere,paint(palette[elements[i]]??0x81726c));
    atom.position.copy(points[i]);atom.scale.setScalar(length*(i===a||i===b?.086:.052));
    scene.add(atom);
  }
  for(const [i,j] of bonds){
    if(!nearby.has(i)||!nearby.has(j))continue;
    const mesh=new THREE.Mesh(stick,support);
    const direction=points[j].clone().sub(points[i]);
    mesh.position.copy(points[i]).lerp(points[j],.5);mesh.scale.set(.018*length,direction.length(),.018*length);
    mesh.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),direction.normalize());scene.add(mesh);
  }
  function lobe(layer,position,x,y,z,radii,sign){
    const mesh=new THREE.Mesh(sphere,phase[sign]);
    mesh.position.copy(position);mesh.scale.fromArray(radii).multiplyScalar(length);
    mesh.quaternion.setFromRotationMatrix(new THREE.Matrix4().makeBasis(x,y,z));layer.add(mesh);
  }
  for(const [i,toward] of [[a,1],[b,-1]]){
    const h=elements[i]==="H";
    lobe(layers[0],points[i].clone().addScaledVector(axis,h?0:toward*.29*length),
      axis,normal,transverse,h?[.57,.57,.57]:[.38,.22,.22],0);
  }
  function piPair(layer,up,side,atoms){
    for(const i of atoms)for(const sign of [0,1]){
      const p=points[i].clone().addScaledVector(up,(sign?-1:1)*.40*length);
      lobe(layer,p,axis,up,side,[.62,.40,order===1.5?.62:.30],sign);
    }
  }
  if(order>1)piPair(layers[1],normal,transverse,order===1.5?aromatic:[a,b]);
  if(order===3)piPair(layers[2],transverse,normal.clone().negate(),[a,b]);
  const render=()=>renderer.render(scene,camera);
  const direction=transverse.clone().multiplyScalar(.90).addScaledVector(normal,.46).addScaledVector(axis,.14).normalize();
  camera.up.copy(normal);camera.position.copy(center).addScaledVector(direction,3.2*length);controls.update();
  controls.addEventListener("change",render);
  const resize=new ResizeObserver(()=>{
    if(!host.clientWidth||!host.clientHeight)return;
    camera.aspect=host.clientWidth/host.clientHeight;camera.updateProjectionMatrix();
    renderer.setSize(host.clientWidth,host.clientHeight);render();
  });
  resize.observe(host);
  return {
    show(visible){layers.forEach((group,i)=>group.visible=visible[i]);render();},
    zoom(factor){
      const offset=camera.position.clone().sub(center);
      const distance=THREE.MathUtils.clamp(offset.length()*factor,controls.minDistance,controls.maxDistance);
      camera.position.copy(center).addScaledVector(offset.normalize(),distance);controls.update();render();
    },
    dispose(){
      resize.disconnect();controls.dispose();sphere.dispose();stick.dispose();materials.forEach(m=>m.dispose());
      renderer.dispose?.();renderer.domElement.remove();
    }
  };
}

export default function BondInspector({geometry,initialBond,onClose}){
  const [index,setIndex]=useState(initialBond),[visible,setVisible]=useState([true,true,true]);
  const panel=useRef(null),host=useRef(null),scene=useRef(null);
  const [a,b,order]=geometry.bonds[index];
  const piCount=order===3?2:order>1?1:0;
  useEffect(()=>{const dialog=panel.current;dialog.showModal();return ()=>dialog.close();},[]);
  useEffect(()=>{
    scene.current=orbitalScene(host.current,geometry,index);
    return ()=>{scene.current.dispose();scene.current=null;};
  },[geometry,index]);
  useEffect(()=>{scene.current.show(visible);},[geometry,index,visible]);
  return <dialog className="bondInspector" ref={panel} aria-label="Bond orbital inspector" onCancel={e=>{e.preventDefault();onClose();}}>
    <div className="toolbar"><h2>Bond orbitals</h2><button onClick={onClose}>Back to molecule</button></div>
    <label>Inspect bond<select value={index} onChange={e=>{setIndex(+e.target.value);setVisible([true,true,true]);}}>
      {geometry.bonds.map((bond,i)=><option key={i} value={i}>{bondName(geometry,bond)}</option>)}</select></label>
    <div className="orbitalViewport"><div ref={host} className="orbitalCanvas" role="img" aria-label={bondName(geometry,geometry.bonds[index])+" orbital overlap"}/>
      <div className="opticsZoom"><button aria-label="Zoom in on bond" onClick={()=>scene.current.zoom(.8)}>+</button>
        <button aria-label="Zoom out from bond" onClick={()=>scene.current.zoom(1.25)}>−</button></div></div>
    <div className="orbitalLayers">{["σ overlap",order===1.5?"Ring π system":piCount===2?"π overlap 1":"π overlap","π overlap 2"].slice(0,piCount+1).map((label,i)=>
      <label key={i}><input type="checkbox" checked={visible[i]} onChange={()=>setVisible(v=>v.map((old,j)=>i===j?!old:old))}/>{label}</label>)}
      <small>Drag to orbit · Scroll or pinch to zoom</small></div>
    <p><strong>{geometry.symbols[a]}{symbols[order]}{geometry.symbols[b]}</strong> · The σ bond comes from head-on overlap ({sigmaOrbital(geometry,a)} with {sigmaOrbital(geometry,b)}) along the line joining the nuclei. {order===3?
      "Two independent pairs of p orbitals overlap sideways in perpendicular planes. Isolate each π overlap to see its orientation.":order===2?
      "One pair of p orbitals overlaps sideways. The lobes on opposite sides of the bond axis together form one π bond.":order===1.5?
      "Each aromatic atom contributes a p orbital to a shared π system. Follow the overlap around the ring.":"A formal single bond has one σ bond."}
      {order===1 && geometry.conjugatedBonds?.includes(index) && " This bond also participates in conjugation with neighboring orbitals."}</p>
    <small>Translucent shapes show idealized bonding lobes. Teal and rust mark opposite orbital phases. Overlapping lobes of matching phase reinforce one another. The shapes are schematic and do not measure electron density.</small>
  </dialog>;
}
