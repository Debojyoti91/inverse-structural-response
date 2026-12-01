# KSI–ISR reduced production

Reduced workflow status: **FAIL**. Extensive validation: **UNVERIFIED**.

Preliminary compliance χ = 13240.2778202 (MV/cm)²/Eh; the preliminary analysis is UNVERIFIED as a scientific prediction until essential validation passes.

Full numerical Hessian/field reconstruction, extensive directions, conventional controls, ±20 MV/cm targets and figures are deferred and UNVERIFIED. Original failures and all checkpoints remain preserved.

```json
{
  "status": "FAIL",
  "scope": "REDUCED: essential validation only; extensive manuscript validation remains UNVERIFIED",
  "completed_stages": {
    "preflight": {
      "status": "PASS",
      "seconds": 1.0792288780212402,
      "finished_epoch": 1795808456.969645
    },
    "hesscheck": {
      "status": "PASS",
      "seconds": 0.07773709297180176,
      "finished_epoch": 1795808457.049414
    },
    "cpks": {
      "status": "PASS",
      "seconds": 115.36488389968872,
      "finished_epoch": 1795808572.4151318
    },
    "preliminary_analysis": {
      "status": "PASS",
      "seconds": 0.0025179386138916016,
      "finished_epoch": 1795811257.437113
    }
  },
  "deferred_validation": {
    "extensive_directional_validation": "UNVERIFIED",
    "full_numerical_Hessian": "UNVERIFIED",
    "full_numerical_field_gradient": "UNVERIFIED",
    "conventional_optimization_controls": "UNVERIFIED",
    "targets_plus_minus_20_MVcm": "UNVERIFIED",
    "figure_generation": "UNVERIFIED"
  },
  "original_diagnostics": "Retained unchanged; see hesscheck.json, sum_rule_origin_analysis.json, original analytical validation and logs. No failed diagnostic is promoted to PASS.",
  "preliminary": {
    "status": "UNVERIFIED",
    "algebra_check": "PASS",
    "chi_MVcm2_per_Eh": 13240.277820158546,
    "harmonic_energy_per_MVcm2_Eh": 3.7763558045492185e-05,
    "mode_sum": 13240.27782015857,
    "source_sha256": {
      "Hessian": "cce27fcca15a86659bb677d589409be41e0bd7f1ccc2e4536266f86a11794d23",
      "analytical_gradient": "be4f9443f1c09a9e6036657cb68411f790e219abf603826c78989dbb84d1c761"
    },
    "created_epoch": 1795811111.079233,
    "scope": "Preliminary prediction from analytical field gradient and recovered analytical mobile Hessian. All original failed diagnostics remain valid; softness or algebraic positivity does not validate missing grid response.",
    "deferred_validation": {
      "extensive_directional_validation": "UNVERIFIED",
      "full_numerical_Hessian": "UNVERIFIED",
      "full_numerical_field_gradient": "UNVERIFIED",
      "conventional_optimization_controls": "UNVERIFIED",
      "targets_plus_minus_20_MVcm": "UNVERIFIED",
      "figure_generation": "UNVERIFIED"
    }
  },
  "reduced_fdcurv.json": {
    "status": "FAIL",
    "directions": [
      "isr",
      "eig0",
      "eig1",
      "eig2"
    ],
    "failed": [
      "eig0",
      "eig1",
      "eig2"
    ],
    "full_validation": "UNVERIFIED",
    "automatic_reconstruction": false,
    "criteria": "Unchanged original scalar, vector, step-size and noise gates"
  },
  "failure": "Essential Hessian-vector validation failed; numerical reconstruction disabled"
}
```
