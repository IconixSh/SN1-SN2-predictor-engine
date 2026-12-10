import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { SVGRenderer } from "three/addons/renderers/SVGRenderer.js";

const V = (x,y,z) => new THREE.Vector3(x,y,z);
const beamColor = 0xffce72;
const rad = Math.PI/180;

function bond(group, start, end, material, radius=.075) {
  const direction = end.clone().sub(start);
  const mesh = new THREE.Mesh(new THREE.CylinderGeometry(radius,radius,direction.length(),12),material);
  mesh.position.copy(start).lerp(end,.5);
  mesh.quaternion.setFromUnitVectors(V(0,1,0),direction.normalize());
  group.add(mesh);
  return mesh;
}

function methylFormate() {
  const molecule = new THREE.Group(), methyl = new THREE.Group();
  const colors = {C:0x526271,O:0xd45341,H:0xf1ece0};
  const atoms=[], symbols=[], bonds=[];
  function atom(parent, symbol, position) {
    const mesh = new THREE.Mesh(new THREE.SphereGeometry(symbol==="H"?.22:.34,16,12),
      new THREE.MeshPhongMaterial({color:colors[symbol]}));
    mesh.position.copy(position);
    parent.add(mesh);atoms.push(mesh);symbols.push(symbol);
  }
  const stick = new THREE.MeshPhongMaterial({color:0xa9b2ac});
  const carbon = V(0,0,0), oxygen = V(-.60,1.05,0), bridge = V(1.34,0,0);
  const formylH = V(-.55,-.95,0);
  atom(molecule,"C",carbon); atom(molecule,"O",oxygen);
  atom(molecule,"O",bridge); atom(molecule,"H",formylH);
  function connect(parent,a,b,start,end,order=1){
    const index=bonds.push([a,b,order])-1;
    for(const offset of order===2?[-.12,.12]:[0]){
      const across=V(.87,.5,0).multiplyScalar(offset);
      const mesh=bond(parent,start.clone().add(across),end.clone().add(across),stick,order===2?.055:.075);
      mesh.userData.bond=index;
    }
  }
  connect(molecule,0,1,carbon,oxygen,2);
  connect(molecule,0,2,carbon,bridge);connect(molecule,0,3,carbon,formylH);
  // O=C–O–C lies in the xy plane. Rotate only the methoxy end about the C–O axis.
  methyl.position.copy(bridge);
  molecule.add(methyl);
  const methylC = V(.60,1.30,0), axis = methylC.clone().normalize();
  const perp = V(-axis.y,axis.x,0);
  atom(methyl,"C",methylC);connect(methyl,2,4,V(0,0,0),methylC);
  for (const phase of [0,120,240]) {
    const h = methylC.clone().addScaledVector(axis,1.09/3)
      .addScaledVector(perp,1.09*Math.sqrt(8/9)*Math.cos(phase*rad));
    h.z += 1.09*Math.sqrt(8/9)*Math.sin(phase*rad);
    atom(methyl,"H",h);connect(methyl,4,atoms.length-1,methylC,h);
  }
  function geometry(){
    const positions=atoms.map(atom=>molecule.worldToLocal(atom.getWorldPosition(V(0,0,0))).toArray());
    return {symbols,positions,bonds,conjugatedBonds:[0,1],
      hybridization:["SP2","SP2","SP2",null,"SP3",null,null,null]};
  }
  return {molecule,methyl,geometry};
}

export function createOpticsScene(host,onBond) {
  let renderer;
  try {
    renderer=new THREE.WebGLRenderer({antialias:true});
    renderer.setPixelRatio(Math.min(devicePixelRatio,2));
  } catch { renderer=new SVGRenderer(); }
  host.appendChild(renderer.domElement);
  const scene=new THREE.Scene(), camera=new THREE.PerspectiveCamera(35,1,.025,120);
  scene.background=new THREE.Color(0x192c31);
  scene.add(new THREE.HemisphereLight(0xfff8e8,0x87a8b4,2.1));
  const key=new THREE.DirectionalLight(0xffefd3,2.3);
  key.position.set(-3,6,4); scene.add(key);
  const orbit=new OrbitControls(camera,renderer.domElement);
  orbit.enablePan=false; orbit.minDistance=.6; orbit.maxDistance=45;
  const bench=new THREE.Group();
  scene.add(bench);
  const hardware=new THREE.MeshPhongMaterial({color:0x849a97});
  const base=new THREE.MeshPhongMaterial({color:0x405657});
  const glow=new THREE.MeshBasicMaterial({color:beamColor});
  function box(x,y,z,sx,sy,sz,material) {
    const mesh=new THREE.Mesh(new THREE.BoxGeometry(sx,sy,sz),material);
    mesh.position.set(x,y,z); bench.add(mesh); return mesh;
  }
  function ring(x,r,group=bench) {
    const mesh=new THREE.Mesh(new THREE.TorusGeometry(r,.052,8,48),hardware);
    mesh.rotation.y=Math.PI/2; mesh.position.x=x; group.add(mesh);
  }
  function filter(x) {
    const group=new THREE.Group();
    group.position.x=x; bench.add(group); ring(0,.85,group);
    for(let i=-3;i<=3;i++){
      const z=i*.22, y=Math.sqrt(.83**2-z**2);
      bond(group,V(0,-y,z),V(0,y,z),hardware,.025);
    }
    return group;
  }
  box(0,-1.25,0,11.8,.18,1.45,base);
  for(const x of [-5,-3,-1,1,3,5]) box(x,-.94,0,.13,.61,.15,hardware);
  box(-5.16,0,0,.62,.98,1.06,base); box(-4.82,0,0,.06,.52,.55,glow);
  filter(-3);
  const analyzer=filter(3);
  for (const x of [-1.18,1.18]) ring(x,.7);
  const cell=new THREE.Mesh(new THREE.CylinderGeometry(.69,.69,2.36,40,1,true),
    new THREE.MeshBasicMaterial({color:0x9ddddd,transparent:true,opacity:.15,depthWrite:false,side:THREE.DoubleSide}));
  cell.rotation.z=Math.PI/2; bench.add(cell);
  box(5,0,0,.12,2.05,1.96,new THREE.MeshPhongMaterial({color:0xb4beb8}));
  const spotMaterial=new THREE.MeshBasicMaterial({color:beamColor,transparent:true,depthWrite:false});
  const spot=new THREE.Mesh(new THREE.CircleGeometry(.44,36),spotMaterial);
  spot.rotation.y=-Math.PI/2; spot.position.x=4.925; bench.add(spot);

  // Sample fixed transverse directions before the polarizer, then draw the
  // transmitted electric field along each filter's axis. Distances are schematic.
  const waves=[];
  function wave(x0,x1,beforeFilter,afterAnalyzer,orientation=0) {
    const count=96;
    const vertices=new THREE.Float32BufferAttribute(new Float32Array(count*3),3);
    const geometry=new THREE.BufferGeometry().setAttribute("position",vertices);
    const line=new THREE.Line(geometry,new THREE.LineBasicMaterial({color:beamColor,transparent:true,opacity:beforeFilter?.62:1}));
    line.frustumCulled=false; bench.add(line);
    waves.push({line,vertices,x0,x1,beforeFilter,afterAnalyzer,orientation});
  }
  for(const angle of [0,55,112]) wave(-4.78,-3,true,false,angle*rad);
  wave(-3,3,false,false); wave(3,4.92,false,true);

  const {molecule,methyl,geometry}=methylFormate();
  molecule.scale.setScalar(.23); molecule.position.x=-.14; scene.add(molecule);
  let angle=0, close=false, running=false, phase=0, frame=0, previous=0;
  const surface=renderer.domElement;
  let press=null;
  function down(event){
    press=close && event.isPrimary && event.button===0 ? [event.clientX,event.clientY] : null;
  }
  function move(event){
    if(press && Math.hypot(event.clientX-press[0],event.clientY-press[1])>4)press=null;
  }
  function release(event){
    move(event);
    if(!press)return;
    press=null;
    const rect=surface.getBoundingClientRect();
    const cursor=new THREE.Vector2(2*(event.clientX-rect.left)/rect.width-1,1-2*(event.clientY-rect.top)/rect.height);
    const ray=new THREE.Raycaster();ray.setFromCamera(cursor,camera);
    const [hit]=ray.intersectObject(molecule,true);
    const index=hit?.object.userData.bond;
    if(index!==undefined)onBond({index,geometry:geometry()});
  }
  surface.addEventListener("pointerdown",down);surface.addEventListener("pointermove",move);
  surface.addEventListener("pointerup",release);
  const render=()=>renderer.render(scene,camera);
  orbit.addEventListener("change",render);
  function drawLight() {
    const amplitude=Math.cos(angle*rad);
    analyzer.rotation.x=angle*rad;
    spotMaterial.opacity=amplitude**2;
    for(const {line,vertices,x0,x1,beforeFilter,afterAnalyzer,orientation} of waves){
      const tilt=afterAnalyzer?angle*rad:orientation;
      line.visible=!afterAnalyzer || Math.abs(amplitude)>1e-6;
      for(let i=0;i<vertices.count;i++){
        const x=x0+(x1-x0)*i/(vertices.count-1);
        const value=.31*(afterAnalyzer?amplitude:1)*Math.sin(6*x-phase+(beforeFilter?orientation*2:0));
        vertices.setXYZ(i,x,value*Math.cos(tilt),value*Math.sin(tilt));
      }
      vertices.needsUpdate=true;
    }
    render();
  }
  function tick(time) {
    if(previous) phase+=(time-previous)*.003;
    previous=time; drawLight(); frame=requestAnimationFrame(tick);
  }
  function playback() {
    cancelAnimationFrame(frame); previous=0;
    if(running && !close) frame=requestAnimationFrame(tick);
  }
  function fit() {
    orbit.target.set(0,0,0);
    const distance=(close?1.7:12.8)/Math.min(1.35,camera.aspect);
    camera.position.copy(close?V(.15,.13,1):V(-.34,.32,1)).normalize().multiplyScalar(distance*1.66);
    orbit.update(); render();
  }
  const resize=new ResizeObserver(()=>{
    const {width,height}=host.getBoundingClientRect();
    if(!width||!height)return;
    camera.aspect=width/height; camera.updateProjectionMatrix();
    renderer.setSize(width,height); fit();
  });
  resize.observe(host);
  return {
    geometry,
    conformer(value){methyl.rotation.x=value==="cis"?0:Math.PI;render();},
    analyzer(value){angle=value;drawLight();},
    focus(value){close=value;bench.visible=!close;fit();playback();},
    play(value){running=value;playback();},
    zoom(factor){
      const offset=camera.position.clone().sub(orbit.target);
      const distance=THREE.MathUtils.clamp(offset.length()*factor,orbit.minDistance,orbit.maxDistance);
      camera.position.copy(orbit.target).add(offset.normalize().multiplyScalar(distance));orbit.update();render();
    },
    dispose(){
      surface.removeEventListener("pointerdown",down);surface.removeEventListener("pointermove",move);
      surface.removeEventListener("pointerup",release);
      cancelAnimationFrame(frame);resize.disconnect();orbit.dispose();
      const materials=new Set(), geometries=new Set();
      scene.traverse(obj=>{if(obj.geometry)geometries.add(obj.geometry);if(obj.material)materials.add(obj.material);});
      geometries.forEach(g=>g.dispose());materials.forEach(m=>m.dispose());
      renderer.dispose?.();renderer.domElement.remove();
    }
  };
}
