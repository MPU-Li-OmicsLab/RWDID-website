(() => {
  "use strict";
  const esc = value => String(value ?? "").replace(/[&<>"']/g, character => ({
    "&":"&amp;", "<":"&lt;", ">":"&gt;", '"':"&quot;", "'":"&#39;"
  }[character]));
  const n = (value, digits = 3) => Number(value).toFixed(digits);

  function binary(rule) {
    const lower = n(rule.value1);
    if (rule.range_direction === "middle") return `${lower}–${n(rule.value2)}`;
    if (rule.range_direction === "high") return `≥ ${lower}`;
    if (rule.range_direction === "low") return `≤ ${lower}`;
    return `Point ${lower}`;
  }

  function continuous(rule) {
    if (rule.range_direction === "middle") return `${n(rule.value1)}–${n(rule.value2)}`;
    if (rule.range_direction === "high") return `Adequacy ≥ ${n(rule.value1)}`;
    if (rule.range_direction === "low") return `Moderation ≤ ${n(rule.value1)}`;
    return `Point target ${n(rule.value1)}`;
  }

  document.addEventListener("DOMContentLoaded", async () => {
    try {
      await window.RWDIDPaletteReady;
      const response = await fetch("data/rwdid_parameters.json?v=8.1.0", { cache: "no-store" });
      if (!response.ok) throw new Error("Parameter file could not be loaded.");
      const parameters = await response.json();
      const body = document.getElementById("parameter-table-body");

      body.innerHTML = parameters.components.map((component, index) => {
        const binaryWeight = Number(component.beta) / Number(parameters.beta_sum) * 100;
        const continuousWeight =
          Number(component.continuous_beta) / Number(parameters.continuous_beta_sum) * 100;

        return `<tr>
          <td><span class="table-dot" style="background:var(--friendly-${(index % 13) + 1})"></span>${esc(component.display_name)}</td>
          <td>${binary(component.binary)}</td>
          <td>${n(component.beta, 4)}</td>
          <td>${n(binaryWeight, 2)}%</td>
          <td>${continuous(component.continuous)}</td>
          <td>${n(component.continuous.support_p1, 2)}–${n(component.continuous.support_p99, 2)}</td>
          <td>${n(component.continuous_beta, 4)}</td>
          <td>${n(continuousWeight, 2)}%</td>
        </tr>`;
      }).join("");

      const status = document.getElementById("parameter-version");
      if (status) {
        status.textContent =
          `Model 2 · 21 covariates · binary β sum ${n(parameters.beta_sum, 6)} · continuous β sum ${n(parameters.continuous_beta_sum, 6)}`;
      }

      document.getElementById("boot-state").hidden = true;
      document.getElementById("methods-content").hidden = false;
    } catch (error) {
      const boot = document.getElementById("boot-state");
      boot.classList.add("boot-error");
      boot.innerHTML =
        `<strong>Methods page could not be initialized.</strong><p>${esc(error.message)}</p>`;
    }
  });
})();
