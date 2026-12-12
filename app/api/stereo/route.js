import {runWorker} from "../worker";
export async function POST(request){
  const data=await request.json().catch(()=>null);
  if(!data || ["a","b"].some(k=>typeof data[k]!=="string" || data[k].length>160))
    return Response.json({error:"Enter a name or SMILES for each structure."},{status:400});
  return runWorker("stereo_compare.py",data);
}
