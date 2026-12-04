import {runWorker} from "../worker";

export const runtime = "nodejs";

export async function POST(request) {
  let data;
  try {
    data = await request.json();
    if (["substrate","solvent","strength","temperature","nucleophile"].some(
      key => typeof data?.[key] !== "string" || data[key].length > 160
    )) throw Error();
  } catch {
    return Response.json({error: "Check the reaction inputs."}, {status: 400});
  }
  return runWorker("web_predict.py", data);
}
