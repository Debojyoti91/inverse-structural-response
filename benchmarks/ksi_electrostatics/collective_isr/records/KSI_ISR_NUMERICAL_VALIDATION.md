# KSI–ISR numerical validation

Workflow classification: **RUNNING**.

All criteria were stored in `NUMERICAL_PROTOCOL.json` before the corresponding displaced-geometry results were inspected. Original CPKS gates remain relative virtual≤1e-6, occupied absolute≤1e-10, first-order idempotency≤1e-8, and absolute electron-count deviation≤1e-8. Original scalar curvature tolerance remains 5% or its pre-existing SCF-noise bound, with positive finite-difference curvature. Original field-gradient checks retain all steps 0.0005, 0.001 and 0.002 bohr and the 2% or original measured-noise bound.

The additional Hessian-vector gate is ||[G(+hd)−G(−hd)]/(2h)−Hd||₂ ≤ max(0.05||Hd||₂,3 max(σ_G,1e-9)/h), where σ_G is the previously measured vector gradient repeat error. A separate 2% or noise-aware step-convergence test compares h=0.005 and 0.01 bohr, with h=0.0025 and tighter SCFs when needed. Scalar directional curvatures alone cannot establish Hessian-vector accuracy.

## preflight.json

```json
{
  "status": "PASS",
  "complex_gates": {
    "vir_rel": 4.398491483441736e-08,
    "occ_abs": 3.411544331439752e-14,
    "idempotency_rel": 5.70694410082441e-13,
    "electron_count_abs": 7.258776912877352e-14
  },
  "protocol_sha256": "69ae9d6fc531ff6decbb9af22aa74da44f1dfe67900c58066b6e44a75850ff04",
  "input_manifest_sha256": "b46ddc875272801a07c2cd8732d12cf0865a2236eca37106fe03250fc4647328",
  "python": "/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python",
  "numpy": "2.4.6",
  "pyscf": "2.14.0"
}
```

## hesscheck.json

```json
{
  "status": "PASS",
  "sum_rules": {
    "translation_max_abs": 0.00022057703383901968,
    "translation_rms": 3.309524119761626e-05,
    "rotation_max_abs": 0.01455885296838778,
    "rotation_rms": 0.002200385119563346,
    "hessian_max_abs": 0.9458519178939175,
    "translation_per_atom": [
      8.74485893190291e-05,
      0.00010828301382222412,
      9.050379167547305e-05,
      0.0001137284998120683,
      8.587069197039418e-05,
      5.991866313791218e-05,
      0.00018524043706544932,
      8.956783524564198e-07,
      1.6859024624968995e-06,
      1.7119840134720398e-05,
      7.287034054037014e-06,
      1.4204117463725128e-06,
      9.775267952961965e-06,
      6.905390881848629e-05,
      0.000111805764750808,
      6.792449607744903e-05,
      9.7412187736453e-05,
      0.00013442477173451813,
      6.785680574739052e-05,
      0.00025837304309448057,
      8.377577183073729e-07,
      6.339461481098105e-07,
      3.664765954680996e-05,
      4.53784843590667e-06,
      6.90648090626889e-07,
      8.353340674016035e-06,
      7.566759118878024e-05,
      0.00011874803593711543,
      6.103098870687122e-05,
      5.4100569276048956e-05,
      8.49659343873538e-05,
      7.497898000501094e-05,
      0.00025261113265713823,
      7.978982560987376e-07,
      5.099974117549668e-06,
      2.1976583095512335e-05,
      1.1615829744704294e-05,
      8.354849502178071e-07,
      8.625236500479033e-06,
      5.000863051123504e-05,
      7.015765326190187e-05,
      0.00037165574103114533,
      0.0002365916476760856,
      4.660251909844675e-07,
      6.307067223646142e-07,
      2.7185166674958072e-06,
      5.4764592581860425e-06,
      5.38333383159534e-05,
      7.678854350089058e-05,
      5.7356457201646155e-05,
      4.56893642038658e-05,
      4.634785482947206e-05,
      6.395261412896605e-05,
      0.00027591528918270193,
      1.7909655927385138e-05,
      5.936932040088604e-07,
      3.7943114217143334e-06,
      7.291364613140397e-07,
      4.569627110643044e-06,
      8.941994585332406e-07,
      6.107288904820399e-06,
      1.906464389565017e-05
    ]
  },
  "formal_translation_precision_status": "FAIL",
  "formal_rotation_precision_status": "FAIL",
  "sum_rule_precision_limits": {
    "translation_Eh_bohr2": 1e-06,
    "rotation_Eh_bohr": 1e-05
  },
  "sum_rule_interpretation": "diagnostic limitations of fixed-grid analytical Hessian; acceptance of ISR additionally requires actual Hessian-vector finite differences",
  "boundary_note": "Asp103 C39 and other listed boundary atoms are fixed; local rotational modes may be boundary-coupled. Softness does not establish field controllability.",
  "reference_departure": {
    "name": "Tyr32_Tyr57",
    "donor": 19,
    "hydrogen": 25,
    "acceptor": 32,
    "OO_A": 2.630792230865922,
    "OH_A": 0.9768923056508865,
    "HA_A": 1.6562103681299418,
    "angle_deg": 175.0308868983425,
    "crystal_OO_A": 2.4057765897938217,
    "dev_from_crystal_A": 0.22501564107210026,
    "hydrogen_only_OO_A": 2.3860331936381023,
    "change_from_H_only_A": 0.24475903722781966,
    "proton_transfer_indicator": false,
    "flag_departure": true
  }
}
```

## probe_cpks.json

```json
{
  "status": "PASS",
  "all_45_directions_pass": true,
  "corrected_atoms": [
    0,
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    10,
    11,
    12,
    13,
    14
  ],
  "maxima": {
    "vir_rel": 3.951824031721559e-09,
    "occ_abs": 1.4042755366675111e-14,
    "idempotency_rel": 1.7929996609318333e-13,
    "electron_count_abs": 4.722828031433757e-14
  }
}
```

## analytic_field_gradient.json

```json
{
  "status": "PASS",
  "cpks_and_compatibility_status": "PASS",
  "field_reconstruction_MVcm": -30.582586121429735,
  "reference_field_MVcm": -30.582586121429735,
  "reconstruction_difference": 0.0,
  "invariance": {
    "passes": true,
    "tests": [
      {
        "kind": "translation",
        "axis": 0,
        "normalized_direction_derivative": 0.00023546493339754448,
        "bound": 0.04650645986714608,
        "passes": true
      },
      {
        "kind": "translation",
        "axis": 1,
        "normalized_direction_derivative": -9.030837889723031e-06,
        "bound": 0.04650645986714608,
        "passes": true
      },
      {
        "kind": "translation",
        "axis": 2,
        "normalized_direction_derivative": 1.4570457511631218e-05,
        "bound": 0.04650645986714608,
        "passes": true
      },
      {
        "kind": "rotation",
        "axis": 0,
        "normalized_direction_derivative": -3.502055933345127e-05,
        "bound": 0.04650645986714608,
        "passes": true
      },
      {
        "kind": "rotation",
        "axis": 1,
        "normalized_direction_derivative": 0.00023200768564934915,
        "bound": 0.04650645986714608,
        "passes": true
      },
      {
        "kind": "rotation",
        "axis": 2,
        "normalized_direction_derivative": 1.0386396349204574e-05,
        "bound": 0.04650645986714608,
        "passes": true
      }
    ],
    "translation": [
      0.0018540527396302964,
      -7.110888864703124e-05,
      0.00011472789717759113
    ],
    "translation_norm": 0.0018589595277374964,
    "rotation": [
      -0.0021029381401271863,
      0.013914875465816046,
      0.000650671245291834
    ],
    "rotation_norm": 0.014087919687442165,
    "gradient_max_abs": 61.94558823956021
  },
  "definition": "(V_C-V_O)/L, complex-minus-isolated-probe; response, moving basis/site and length derivative retained"
}
```

## checkpoint_restart_test.json

```json
{
  "status": "PASS",
  "completed_stages_reused": [
    "preflight",
    "hesscheck",
    "cpks"
  ],
  "completed_field_pairs_reused": 2,
  "cached_results_bitwise_equivalent": true,
  "reuse_check_elapsed_seconds": 0.012187957763671875,
  "checkpoint_sources": "Geometry-hashed accepted SCF arrays and properties; completed probe CPKS/Hessian analysis stages; original complex response/Hessians read only."
}
```

## stability_integration_test.json

```json
{
  "internal_stable": true,
  "external_stable": true,
  "davidson_records": [
    {
      "eigenvalues": [
        1.249032853114911,
        1.5165722790022902,
        1.6040283497708958,
        1.9349090735658572,
        2.2809756884060137
      ],
      "converged": [
        true,
        true,
        true,
        true,
        true
      ],
      "true_residual_norms": [
        3.9320008509616036e-05,
        3.2762993395732965e-05,
        4.943963239320807e-05,
        3.1642439212507536e-05,
        0.00020666908038900853
      ],
      "attempts": 1,
      "tol": 1e-06,
      "nroots": 5,
      "residual_limit": 0.001
    },
    {
      "eigenvalues": [
        0.2857061419354501,
        0.36620592060914836,
        0.36758165156440054,
        0.44619480382949994,
        0.5151788063212588
      ],
      "converged": [
        true,
        true,
        true,
        true,
        true
      ],
      "true_residual_norms": [
        1.9076801545752923e-05,
        5.650565390589732e-06,
        3.106624565703181e-06,
        6.647436104022011e-06,
        3.6356263790038053e-05
      ],
      "attempts": 1,
      "tol": 1e-06,
      "nroots": 5,
      "residual_limit": 0.001
    },
    {
      "eigenvalues": [
        0.25540103725003743,
        0.31883105852205457,
        0.33766561682253504,
        0.3814288810860438,
        0.4720282512453589
      ],
      "converged": [
        true,
        true,
        true,
        true,
        true
      ],
      "true_residual_norms": [
        2.9630250932593744e-05,
        4.9793813096594966e-05,
        6.285899870805728e-05,
        5.095404167048645e-05,
        6.348465468402932e-05
      ],
      "attempts": 1,
      "tol": 1e-06,
      "nroots": 5,
      "residual_limit": 0.001
    }
  ],
  "davidson_converged": true,
  "all_tested_channels_stable": true,
  "nroots": 5,
  "tol": 1e-06,
  "negative_eigenvalue_limit": -1e-05,
  "passes": true,
  "test_system": "Water fixture; DF-B3LYP/6-31G(d,p),grid4; not the KSI system",
  "seconds": 1.3456199169158936
}
```

## sum_rule_origin_analysis.json

```json
{
  "status": "FAIL",
  "scope": "Formal rigid-body precision of recovered analytical full Hessian; diagnostic, not a replacement for finite-difference validation. The coordinate origin changes rotation residuals when translational invariance is already violated.",
  "precision_limits": {
    "translation_Eh_bohr2": 1e-06,
    "rotation_Eh_bohr": 1e-05
  },
  "origin_centroid_bohr": [
    16.915998558537343,
    -38.50042918413826,
    -69.55540912372173
  ],
  "grid_attribution": "Missing XC grid response is known; these residuals alone do not uniquely decompose grid, DF, and response errors."
}
```

## independent_output_audit.json

```json
{
  "status": "UNVERIFIED",
  "epoch": 1795810118.10558,
  "scope": "Independent provenance and pure numerical cross-checks of existing checkpoints; does not replace electronic-response or finite-difference validation. Missing production stages remain UNVERIFIED.",
  "checks": [
    {
      "check": "original_CPKS_thresholds",
      "status": "PASS",
      "evidence": null
    },
    {
      "check": "original_files_SHA256",
      "status": "PASS",
      "evidence": {
        "files": 743,
        "mismatches": []
      }
    },
    {
      "check": "production_kernel_provenance",
      "status": "PASS",
      "evidence": {
        "kernels": [
          "pipeline.py",
          "numerics.py",
          "qm.py",
          "common.py",
          "supervisor.py"
        ],
        "documented_revisions": "source_revisions.json; initial source archived unchanged"
      }
    },
    {
      "check": "all_45_probe_CPKS_gates",
      "status": "PASS",
      "evidence": {
        "directions": 45,
        "maxima": {
          "vir_rel": 3.951824031721559e-09,
          "occ_abs": 1.4042755366675111e-14,
          "idempotency_rel": 1.7929996609318333e-13,
          "electron_count_abs": 4.722828031433757e-14
        }
      }
    },
    {
      "check": "fdcheck.json",
      "status": "UNVERIFIED",
      "evidence": "Stage has not produced this result"
    },
    {
      "check": "fdcurv.json",
      "status": "UNVERIFIED",
      "evidence": "Stage has not produced this result"
    },
    {
      "check": "compliance.json",
      "status": "UNVERIFIED",
      "evidence": "Stage has not produced this result"
    },
    {
      "check": "targets.json",
      "status": "UNVERIFIED",
      "evidence": "Stage has not produced this result"
    },
    {
      "check": "controls.json",
      "status": "UNVERIFIED",
      "evidence": "Stage has not produced this result"
    },
    {
      "check": "field_gradient_mobile_selection",
      "status": "PASS",
      "evidence": null
    },
    {
      "check": "four_independent_core_targets",
      "status": "UNVERIFIED",
      "evidence": {
        "completed": 0
      }
    }
  ]
}
```

## input_integrity.json

```json
{
  "status": "PASS",
  "files": 743,
  "verified_epoch": 1795810034.289272
}
```

## Stability numerical settings

Target electronic-state stability retains the original five-root Davidson calculation with tolerance 1e-6 and the -1e-5 negative-eigenvalue criterion. The explicit settings are in `STABILITY_PROTOCOL.json`. Returned convergence flags and independently evaluated eigenpair residuals are recorded for every real/complex/spin channel tested. The standard Davidson residual tolerance is sqrt(1e-6)=1e-3; the 1e-6 parameter must not be misreported as a 1e-6 eigenvector residual bound. A controlled checkpoint restart restored these explicit settings before any target calculation; the initial and revised source hashes are preserved in `source_revisions.json`.

## Methodological failures and correction coverage

Analytical derivative failures remain explicitly FAIL even if a separately validated numerical estimator is subsequently adopted. A symmetric secant correction is fitted only to measured derivative columns; new ISR/mode directions and independent random hold-outs test it. Its unmeasured subspace remains model-dependent. A failed or nonpositive secant model invokes a complete canonical mobile finite-difference Hessian, not eigenvalue clipping. A nonpositive or unvalidated numerical Hessian is an unresolved scientific failure and stops ISR production.

Field-gradient corrections, if required, use all 186 canonical field differences at 0.002 bohr, followed by smaller-step and noncanonical validation. The training step is not misrepresented as independent evidence; 0.0005/0.001-bohr and directional checks provide independent validation.

Checkpoint and input integrity: see manifests and `results/input_integrity.json`. No failed original complex CPKS response is used in any downstream contraction.
