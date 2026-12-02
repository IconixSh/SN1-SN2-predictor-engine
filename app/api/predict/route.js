import { spawn } from "node:child_process";
import path from "node:path";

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
  try {
    const result = await new Promise((resolve, reject) => {
      const worker = spawn(process.env.PREDICTOR_PYTHON || "python",
        [path.resolve("web_predict.py")], {windowsHide: true, stdio: ["pipe","pipe","ignore"]});
      const chunks = [];
      const timer = setTimeout(() => worker.kill(), 45000);
      worker.stdout.on("data", chunk => chunks.push(chunk));
      worker.on("error", reject);
      worker.stdin.on("error", reject);
      worker.on("close", code => {
        clearTimeout(timer);
        if (code !== 0) return reject(Error());
        try { resolve(JSON.parse(Buffer.concat(chunks).toString())); }
        catch (error) { reject(error); }
      });
      worker.stdin.end(JSON.stringify(data));
    });
    return Response.json(result, {status: result.error ? 422 : 200});
  } catch {
    return Response.json({error: "Prediction engine unavailable. Check the Python environment and try again."}, {status: 503});
  }
}
