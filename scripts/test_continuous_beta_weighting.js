#!/usr/bin/env node
"use strict";

const fs = require("fs");
const path = require("path");
const root = path.resolve(__dirname, "..");
const params = JSON.parse(fs.readFileSync(path.join(root, "data/rwdid_parameters.json"), "utf8"));
const betaRows = fs.readFileSync(
  path.join(root, "data/beta_coefficients_training_continuous.csv"), "utf8"
).trim().split(/\r?\n/);
const auditRows = fs.readFileSync(
  path.join(root, "data/beta_weight_audit_continuous.csv"), "utf8"
).trim().split(/\r?\n/);
const scoring = require(path.join(root, "assets/scoring.js"));

function assert(condition, message) {
  if (!condition) throw new Error(message);
}
function close(a, b, tolerance = 1e-10) {
  return Math.abs(Number(a) - Number(b)) <= tolerance;
}

assert(params.components.length === 15, "Expected 15 components.");
assert(betaRows.length === 16, "Continuous beta CSV should contain a header and 15 rows.");
assert(auditRows.length === 17, "Continuous beta audit should contain a header, 15 components and a sum row.");

const betaHeader = betaRows[0].replace(/^\uFEFF/, "").split(",").map(value => value.replace(/^"|"$/g, ""));
const auditHeader = auditRows[0].replace(/^\uFEFF/, "").split(",").map(value => value.replace(/^"|"$/g, ""));
const betaFoodIndex = betaHeader.indexOf("food");
const betaEstimateIndex = betaHeader.indexOf("estimate");
const auditFoodIndex = auditHeader.indexOf("food");
const auditWeightIndex = auditHeader.indexOf("normalized_beta_weight");
assert(betaFoodIndex >= 0 && betaEstimateIndex >= 0, "Continuous beta CSV is missing required columns.");
assert(auditFoodIndex >= 0 && auditWeightIndex >= 0, "Continuous beta audit is missing required columns.");

const csvValue = (line, index) => line.split(",")[index].replace(/^"|"$/g, "");
params.components.forEach((component, index) => {
  assert(csvValue(betaRows[index + 1], betaFoodIndex) === component.food,
    `Continuous beta CSV component order mismatch at row ${index + 1}.`);
  assert(close(csvValue(betaRows[index + 1], betaEstimateIndex), component.continuous_beta, 1e-12),
    `Continuous beta CSV does not match JSON for ${component.food}.`);
  assert(csvValue(auditRows[index + 1], auditFoodIndex) === component.food,
    `Continuous beta audit component order mismatch at row ${index + 1}.`);
  assert(close(csvValue(auditRows[index + 1], auditWeightIndex), component.continuous_beta_weight, 1e-10),
    `Continuous beta audit weight does not match JSON for ${component.food}.`);
});

const sumBeta = params.components.reduce((sum, component) =>
  sum + Number(component.continuous_beta), 0);
const normalizedWeights = params.components.map(component =>
  Number(component.continuous_beta) / Number(params.continuous_beta_sum)
);

assert(close(sumBeta, params.continuous_beta_sum, 1e-10),
  "Continuous beta sum does not match the frozen parameter denominator.");
assert(normalizedWeights.every(weight => weight > 0),
  "Expected positive normalized weights because all continuous beta coefficients and their sum are negative.");
assert(close(normalizedWeights.reduce((a, b) => a + b, 0), 1, 1e-10),
  "Continuous normalized beta weights must sum to one.");
assert(params.components.every(component =>
  close(component.continuous_beta_weight,
    Number(component.continuous_beta) / Number(params.continuous_beta_sum), 1e-10)),
  "Stored continuous beta weights do not match beta / sum(beta).");

const targetIntakes = Object.fromEntries(params.components.map(component => {
  const rule = component.continuous;
  if (rule.range_direction === "middle") {
    return [component.food, (Number(rule.value1) + Number(rule.value2)) / 2];
  }
  return [component.food, Number(rule.value1)];
}));

const allTarget = scoring.calculateScores(targetIntakes, params);
assert(close(allTarget.rwdid_c, 1, 1e-10),
  `All-target profile should produce RWDID-C=1.0, got ${allTarget.rwdid_c}.`);

const oneComponentBelowTarget = { ...targetIntakes, citrus_fruits: 0 };
const oneBelow = scoring.calculateScores(oneComponentBelowTarget, params);
const expectedOneBelow = 1 - normalizedWeights[0];
assert(close(oneBelow.rwdid_c, expectedOneBelow, 1e-10),
  "A one-component reduction must change RWDID-C by its continuous beta weight.");

const zeroIntakes = Object.fromEntries(params.components.map(component => [component.food, 0]));
const zeroResult = scoring.calculateScores(zeroIntakes, params);
assert(zeroResult.rwdid_c >= 0 && zeroResult.rwdid_c <= 1,
  "Zero-intake profile must remain within the 0-1 theoretical range.");

assert(!close(
  params.components[0].continuous_beta / params.continuous_beta_sum,
  params.components[0].beta / params.beta_sum,
  1e-6
), "Continuous RWDID-C must use its own beta coefficients, not the binary RWDID weights.");

console.log("PASS: 15 continuous beta coefficients and their algebraic denominator reconcile.");
console.log("PASS: normalized continuous beta weights are positive and sum to one.");
console.log("PASS: all-target profile returns RWDID-C=1.0000.");
console.log("PASS: one-component perturbation follows that component's continuous beta weight.");
console.log(`PASS: zero-intake profile remains within 0-1 (RWDID-C=${zeroResult.rwdid_c.toFixed(6)}).`);
console.log("PASS: continuous RWDID-C uses an independent coefficient set from binary RWDID.");
