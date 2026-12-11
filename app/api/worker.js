import { spawn } from "node:child_process";
import path from "node:path";

export async function runWorker(script, data,timeout=45000) {
  try {
    const result = await new Promise((resolve, reject) => {
      const worker = spawn(process.env.PREDICTOR_PYTHON || "python",
        [path.resolve(script)], {windowsHide: true, stdio: ["pipe","pipe","ignore"],
          env:{...process.env,PYTHONIOENCODING:"utf-8"}});
      const chunks = [];
      const timer = setTimeout(() => worker.kill(), timeout);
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
