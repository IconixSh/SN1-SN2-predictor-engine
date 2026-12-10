// Sodium D-line specific rotations in ethanol, Leffingwell, Fig. 1.
export const samples={
  neomenthol:{name:"(+)-Neomenthol",relative:"cis",specific:20.9},
  menthol:{name:"(−)-Menthol",relative:"trans",specific:-50.2}
};
export const pathDm=5, concentration=0.10;
export function sampleAngle(id){
  return Number((samples[id].specific*pathDm*concentration).toFixed(2));
}
export function transmissionAmplitude(analyzer,rotation){
  return Math.cos((analyzer-rotation)*Math.PI/180);
}
export function signedAngle(angle){
  return (angle>0?"+":"")+Number(angle.toFixed(2))+"°";
}
