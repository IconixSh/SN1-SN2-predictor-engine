import {runWorker} from "../worker";
export const runtime="nodejs";
export async function POST(request){
  let data;
  try{data=await request.json()}catch{return Response.json({error:"Invalid edit."},{status:400})}
  if(!Array.isArray(data?.actions)||data.actions.length>80)
    return Response.json({error:"Invalid edit history."},{status:400});
  return runWorker("molecule_builder.py",data);
}
