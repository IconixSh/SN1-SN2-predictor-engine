import {runWorker} from "../worker";

export const runtime="nodejs";

export async function POST(request){
  let data;
  try{
    data=await request.json();
    if(!data || !["reactant","target","partner"].every(k=>typeof (data[k]??"")==="string" && (data[k]??"").length<=160)
      || (data.reagents!==undefined && (!Array.isArray(data.reagents) || data.reagents.length>20))
      || (data.libraryReagent!=null && (typeof data.libraryReagent.name!=="string" || data.libraryReagent.name.length>300 || typeof data.libraryReagent.smiles!=="string" || data.libraryReagent.smiles.length>512)))throw Error();
  }catch{
    return Response.json({error:"Check the molecule names and selected reagents."},{status:400});
  }
  if(data.mode==="retro")return runWorker("retro_engine.py",data,250000);
  return runWorker("route_planner.py",data);
}
