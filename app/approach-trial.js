// Animate an overlay only. The underlying trajectory stays at its checkpoint.
export function animateTrial(approach, draw){
  const reduced=window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  let handle, first;
  function tick(time){
    first??=time;
    const t=(time-first)/850;
    const fraction=reduced?1:Math.max(0,Math.min(1,t,2.7-t));
    const amount=fraction*fraction*(3-2*fraction);
    draw(approach.start.map((x,i)=>x+(approach.stop[i]-x)*amount),amount);
    if(!reduced && t<2.7)handle=requestAnimationFrame(tick);
  }
  handle=requestAnimationFrame(tick);
  return ()=>cancelAnimationFrame(handle);
}
