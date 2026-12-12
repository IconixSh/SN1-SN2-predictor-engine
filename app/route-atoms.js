"use client";
import {useEffect,useRef,useState} from "react";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";

const colors={C:0x536774,H:0xf5f4e8,O:0xda5546,N:0x4881d3,Br:0xa44c32,Cl:0x60a153,I:0x9869b8,Mg:0x74ad7b};

export default function RouteAtoms({model,fraction}){
  const host=useRef(null),update=useRef(null);
  const [failed,fail]=useState(false);
  useEffect(()=>{
    const container=host.current;
    let renderer;
    try{renderer=new THREE.WebGLRenderer({antialias:true});}
    catch{fail(true);return;}
    renderer.setClearColor(0xf2f6f3);
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene(),camera=new THREE.PerspectiveCamera(42,1,.05,500);
    const controls=new OrbitControls(camera,renderer.domElement);
    const bounds=new THREE.Box3();
    for(const point of [...model.start,...model.end]) if(point)bounds.expandByPoint(new THREE.Vector3(...point));
    const sphere=bounds.getBoundingSphere(new THREE.Sphere());
    controls.target.copy(sphere.center);
    camera.position.copy(sphere.center).add(new THREE.Vector3(.4,.2,1).normalize().multiplyScalar(3.8*Math.max(2,sphere.radius)));
    controls.update();
    scene.add(new THREE.HemisphereLight(0xffffff,0x84938e,2));
    const light=new THREE.DirectionalLight(0xffffff,2);light.position.set(3,7,5);scene.add(light);
    const ball=new THREE.SphereGeometry(1,20,16),stick=new THREE.CylinderGeometry(1,1,1,10);
    function mesh(shape,color){
      const obj=new THREE.Mesh(shape,new THREE.MeshStandardMaterial({color}));scene.add(obj);return obj;
    }
    const atoms=model.symbols.map(s=>mesh(ball,colors[s]??0xbb9879));
    const bonds=new Map();
    for(const [phase,list] of [["before",model.before],["after",model.after]])for(const [a,b,order] of list){
      const key=[Math.min(a,b),Math.max(a,b)].join("-");
      if(!bonds.has(key))bonds.set(key,{a,b,before:0,after:0,sticks:[]});
      bonds.get(key)[phase]=order;
    }
    for(const bond of bonds.values()){
      for(let i=0;i<Math.ceil(Math.max(bond.before,bond.after));i++)bond.sticks.push(mesh(stick,0x81918d));
    }
    const axis=new THREE.Vector3(0,1,0),direction=new THREE.Vector3(),offset=new THREE.Vector3();
    const draw=()=>renderer.render(scene,camera);
    update.current=f=>{
      atoms.forEach((atom,i)=>{
        const a=model.start[i],b=model.end[i];
        atom.position.fromArray(a??b);
        if(a&&b)atom.position.lerp(new THREE.Vector3(...b),f);
        atom.scale.setScalar((model.symbols[i]==="H"?.19:.34)*(a?(b?1:1-f):f));
      });
      for(const {a,b,before,after,sticks} of bonds.values()){
        const p=atoms[a].position,q=atoms[b].position;
        direction.subVectors(q,p);const length=direction.length();direction.normalize();
        offset.set(Math.abs(direction.y)>.9?1:0,Math.abs(direction.y)>.9?0:1,0).cross(direction).normalize();
        sticks.forEach((s,i)=>{
          const old=THREE.MathUtils.clamp(before-i,0,1),next=THREE.MathUtils.clamp(after-i,0,1);
          const weight=old*(1-f)+next*f;s.visible=weight>.005;
          s.position.copy(p).lerp(q,.5).addScaledVector(offset,.13*(i-(sticks.length-1)/2));
          s.scale.set(.05*weight,length,.05*weight);s.quaternion.setFromUnitVectors(axis,direction);
          s.material.color.setHex(old===next?0x81918d:old<next?0x168568:0xb15a39);
        });
      }
      draw();
    };
    function resize(){
      const w=Math.max(1,container.clientWidth),h=320;
      renderer.setSize(w,h);camera.aspect=w/h;camera.updateProjectionMatrix();draw();
    }
    const observer=new ResizeObserver(resize);observer.observe(container);resize();
    controls.addEventListener("change",draw);
    return ()=>{
      update.current=null;observer.disconnect();controls.dispose();ball.dispose();stick.dispose();
      scene.traverse(o=>o.material?.dispose());renderer.dispose();renderer.domElement.remove();
    };
  },[model]);
  useEffect(()=>update.current?.(fraction),[model,fraction]);
  return <div ref={host} aria-label="Three-dimensional atom model">{failed&&<p>3D graphics are unavailable. Choose the projection below to inspect this step.</p>}</div>;
}
