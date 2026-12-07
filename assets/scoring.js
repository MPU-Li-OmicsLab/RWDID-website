(function (root, factory) {
  const api = factory();
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.RWDIDScoring = api;
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";

  const TOL = 1e-10;

  function finite(value) {
    const n = Number(value);
    return Number.isFinite(n) ? n : null;
  }

  function decodeItemValue(item, raw) {
    if (raw === null || raw === undefined || raw === "") return null;
    if (String(raw) === "0") return 0;

    if (Number(item.encoding_id) === 0) {
      const grams = Number(raw);
      const portion = Number(item.portion_size_g);
      if (!Number.isFinite(grams) || grams < 0) {
        throw new Error("Invalid grams for " + item.food_item);
      }
      if (!Number.isFinite(portion) || portion <= 0) {
        throw new Error("Missing portion size for " + item.food_item);
      }
      return grams / portion;
    }

    const option = (item.encoding_options || []).find(
      candidate => String(candidate.code) === String(raw)
    );
    if (!option) throw new Error("Invalid response for " + item.food_item);
    return Number(option.value);
  }

  function isDerivedItemIncluded(item, selectedCodes) {
    const rule = String(item.selector_match_rule || "");
    if (rule !== "exactly_one_selected_code") {
      throw new Error("Unsupported selector match rule for " + item.food_item);
    }
    if (!Array.isArray(selectedCodes)) {
      throw new Error("Selector responses must be an array for " + item.food_item);
    }
    const validCodes = (item.selector_options || []).map(option => String(option.code));
    if (selectedCodes.some(code => !validCodes.includes(String(code)))) {
      throw new Error("Invalid type selection for " + item.food_item);
    }
    return selectedCodes.length === 1 &&
      String(selectedCodes[0]) === String(item.selector_value_code);
  }

  function selectorGatedIntake(item, rawAmount, selectedCodes, noIntake = false) {
    if (noIntake) return 0;
    if (!isDerivedItemIncluded(item, selectedCodes)) return 0;
    const value = decodeItemValue(item, rawAmount);
    if (value === null) throw new Error("Missing amount for selected White bread roll.");
    return value;
  }

  function binaryComponentScore(intake, rule) {
    const x = finite(intake);
    if (x === null) return null;
    if (x < -TOL) throw new Error("Negative intake: " + rule.food);

    const direction = String(rule.range_direction);
    const lower = Number(rule.value1);
    const upper = finite(rule.value2);

    if (direction === "middle") {
      return x >= lower - TOL && upper !== null && x <= upper + TOL ? 1 : 0;
    }
    if (direction === "high") return x >= lower - TOL ? 1 : 0;
    if (direction === "low") return x <= lower + TOL ? 1 : 0;
    if (direction === "point") return Math.abs(x - lower) <= TOL ? 1 : 0;

    throw new Error("Unsupported binary direction: " + direction);
  }

  function continuousComponentScore(intake, parameter) {
    const x = finite(intake);
    if (x === null) return null;
    if (x < -TOL) throw new Error("Negative intake: " + parameter.food);

    const lowerSupport = Number(parameter.support_p1);
    const upperSupport = Number(parameter.support_p99);
    const targetLower = Number(parameter.value1);
    const targetUpper = finite(parameter.value2);

    if (![lowerSupport, upperSupport, targetLower].every(Number.isFinite) ||
        upperSupport < lowerSupport) {
      throw new Error("Invalid support for " + parameter.food);
    }

    const clamped = Math.min(upperSupport, Math.max(lowerSupport, x));
    const direction = String(parameter.range_direction);
    let score = 0;

    if (direction === "high") {
      score = targetLower <= lowerSupport + TOL
        ? 1
        : (clamped - lowerSupport) / (targetLower - lowerSupport);
    } else if (direction === "low") {
      score = upperSupport <= targetLower + TOL
        ? 1
        : (upperSupport - clamped) / (upperSupport - targetLower);
    } else if (direction === "middle") {
      if (targetUpper === null ||
          targetUpper < targetLower - TOL ||
          targetUpper < lowerSupport - TOL ||
          targetLower > upperSupport + TOL) {
        throw new Error("Invalid middle interval: " + parameter.food);
      }
      if (clamped >= targetLower - TOL && clamped <= targetUpper + TOL) {
        score = 1;
      } else if (clamped < targetLower - TOL) {
        score = targetLower > lowerSupport + TOL
          ? (clamped - lowerSupport) / (targetLower - lowerSupport)
          : 0;
      } else {
        score = upperSupport > targetUpper + TOL
          ? (upperSupport - clamped) / (upperSupport - targetUpper)
          : 0;
      }
    } else if (direction === "point") {
      if (targetLower < lowerSupport - TOL || targetLower > upperSupport + TOL) {
        throw new Error("Point target outside support: " + parameter.food);
      }
      if (Math.abs(clamped - targetLower) <= TOL) {
        score = 1;
      } else if (clamped < targetLower - TOL) {
        score = targetLower > lowerSupport + TOL
          ? (clamped - lowerSupport) / (targetLower - lowerSupport)
          : 0;
      } else {
        score = upperSupport > targetLower + TOL
          ? (upperSupport - clamped) / (upperSupport - targetLower)
          : 0;
      }
    } else {
      throw new Error("Unsupported continuous direction: " + direction);
    }

    return Math.min(1, Math.max(0, score));
  }

  function validateWeights(components, betaField, betaSum, label) {
    const denominator = Number(betaSum);
    if (!Number.isFinite(denominator) || Math.abs(denominator) < TOL) {
      throw new Error("Invalid " + label + " beta denominator.");
    }

    const weights = components.map(component => {
      const beta = Number(component[betaField]);
      if (!Number.isFinite(beta)) {
        throw new Error("Missing or invalid " + label + " beta for " + component.food);
      }
      return beta / denominator;
    });

    const weightSum = weights.reduce((sum, weight) => sum + weight, 0);
    if (weights.some(weight => weight < -TOL) ||
        Math.abs(weightSum - 1) > 1e-8) {
      throw new Error(
        label + " normalized beta weights must be non-negative and sum to one."
      );
    }
    return weights;
  }

  function calculateScores(intakes, parameters) {
    const components = parameters.components;
    if (!Array.isArray(components) || components.length !== 15) {
      throw new Error("Expected 15 frozen components.");
    }

    const binaryBetaSum = Number(parameters.beta_sum);
    const continuousBetaSum = Number(parameters.continuous_beta_sum);
    const binaryWeights = validateWeights(
      components, "beta", binaryBetaSum, "RWDID"
    );
    const continuousWeights = validateWeights(
      components, "continuous_beta", continuousBetaSum, "RWDID-C"
    );

    let binaryWeightedSum = 0;
    let continuousWeightedSum = 0;
    const rows = [];

    components.forEach((component, index) => {
      const intake = finite(intakes[component.food]);
      if (intake === null) {
        throw new Error("Missing intake for " + component.display_name);
      }

      const binaryScore = binaryComponentScore(intake, component.binary);
      const continuousScore = continuousComponentScore(intake, component.continuous);
      const binaryBeta = Number(component.beta);
      const continuousBeta = Number(component.continuous_beta);
      const binaryWeight = binaryWeights[index];
      const continuousWeight = continuousWeights[index];
      const binaryContribution = binaryScore * binaryWeight;
      const continuousContribution = continuousScore * continuousWeight;

      binaryWeightedSum += binaryScore * binaryBeta;
      continuousWeightedSum += continuousScore * continuousBeta;

      rows.push({
        order: component.order,
        food: component.food,
        display_name: component.display_name,
        intake: intake,
        binary_score: binaryScore,
        binary_beta: binaryBeta,
        binary_normalised_weight: binaryWeight,
        binary_weighted_contribution: binaryContribution,
        continuous_score: continuousScore,
        continuous_beta: continuousBeta,
        continuous_normalised_weight: continuousWeight,
        continuous_weighted_contribution: continuousContribution
      });
    });

    const rwdid = binaryWeightedSum / binaryBetaSum;
    const rwdidC = continuousWeightedSum / continuousBetaSum;

    if (rwdid < -1e-8 || rwdid > 1 + 1e-8 ||
        rwdidC < -1e-8 || rwdidC > 1 + 1e-8) {
      throw new Error("Score outside theoretical range.");
    }

    return {
      rwdid: Math.min(1, Math.max(0, rwdid)),
      rwdid_c: Math.min(1, Math.max(0, rwdidC)),
      beta_sum: binaryBetaSum,
      continuous_beta_sum: continuousBetaSum,
      components: rows
    };
  }

  return {
    decodeItemValue,
    isDerivedItemIncluded,
    selectorGatedIntake,
    binaryComponentScore,
    continuousComponentScore,
    calculateScores
  };
});
