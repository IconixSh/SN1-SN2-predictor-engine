import test from "node:test";
import assert from "node:assert/strict";
import {sampleAngle,transmissionAmplitude} from "./app/polarimetry.mjs";

test("opposite, unequal sample rotations shift the analyzer maxima and extinction angles",()=>{
  assert.equal(sampleAngle("neomenthol"),10.45);
  assert.equal(sampleAngle("menthol"),-25.1);
  for(const rotation of [10.45,-25.1]){
    assert.equal(transmissionAmplitude(rotation,rotation),1);
    assert.ok(Math.abs(transmissionAmplitude(rotation+90,rotation))<1e-12);
    assert.ok(Math.abs(transmissionAmplitude(rotation-45,rotation)**2-.5)<1e-12);
  }
});
