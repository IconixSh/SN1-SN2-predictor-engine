import {runWorker} from "../worker";

export const runtime="nodejs";

export async function POST(request){
  let data;
  try{
    data=await request.json();
    if(!data || !["reactant","target","partner"].every(k=>typeof (data[k]??"")==="string" && (data[k]??"").length<=160)
      || !Array.isArray(data.reagents) || data.reagents.length>20)throw Error();
  }catch{
    return Response.json({error:"Check the molecule names and selected reagents."},{status:400});
  }
  return runWorker("route_planner.py",data);
}
