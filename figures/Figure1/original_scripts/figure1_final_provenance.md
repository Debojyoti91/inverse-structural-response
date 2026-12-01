# Figure 1 final: provenance and analytical model

The conceptual framework follows the ISR derivation and Figure 1 legend in `Pyscf_calc_run/publication_finalization/FINAL_MANUSCRIPT_v3.docx`. The manuscript and its original legend have not been edited; the redesigned figure needs a matching replacement legend.

## Molecular illustration and mapping

The 1,2,4-triazine reference coordinates and first-order ISR displacement vectors are read from `ISR_Publication_Figures/Figure_2/fig1_geometry.csv`, the copied archive table originally at `Pyscf_calc_run/publication_finalization/SOURCE_DATA/Fig2/fig1_geometry.csv` (SHA-256 `9ad15e45651bf2fd485e8cc90e9228c4a68efba948baf782409d3bada8e0e355`). Coordinates and displacement components are in Å. The archived positive 0.010 e target is used; displayed in-plane arrows are amplified 60-fold. Bond connectivity is inferred from interatomic distances. The property graphic, displacement-connecting arrow and forward/inverse mapping arrows are schematic: dot positions are not reported electronic measurements. No new quantum-chemical calculation was performed.

## Harmonic model

The contour plot is a dimensionless example, not molecular data. Its energy is `E(q) = qᵀHq/2`, with `H = [[1.7, -0.8], [-0.8, 3.1]]`, `g = [1, 1]` and prescribed change `ΔP = 1.8`. The constraint is `gᵀq = ΔP`. The Hessian is positive definite. The analytical constrained solution is `q_ISR = (1.096875, 0.703125)`; the minimum-norm gradient step is `q_unweighted = (0.9, 0.9)`. Both satisfy the constraint. Their model energies are 1.17196875 and 1.296, respectively. The two emphasized solid and dashed ellipses are the actual quadratic energy contours through these endpoints. The eight flat blue bands and their increasing-strain color scale are evaluations of the same quadratic surface and do not represent molecular measurements. The script verifies positive definiteness, both constraints, stationarity and energy ordering. Positive definiteness gives a unique constrained minimum.

## Validation illustrations

Algebraic attainment is a schematic coincidence of the model response with the target. The independent-QM diagram is a schematic endpoint and possible signed residual ΔP_QM − ΔP_target; it is not an actual QM evaluation and does not prescribe success or failure. The physical-realizability plot is the same illustrative double-well model as v2, `E_nonlin(z) = 0.55 z²(z − 2.1)² + 0.035 z²`, with local quadratic Taylor approximation `E_harm(z) = (0.55 × 2.1² + 0.035) z²`. These curves do not assert a molecular conformational branch or global optimum.

## Suggested caption

**Figure 1 | Inverse structural response as a constrained electronic-to-nuclear map.** **a,** Forward and inverse mapping, illustrated with the archived 1,2,4-triazine reference geometry and first-order ISR displacement vectors (×60); the observable graphic is schematic. **b,** Illustrative harmonic energy contours, the electronic constraint, and the Hessian-weighted minimum-energy and unweighted displacements satisfying the same constraint; highlighted contours show their different strain energies. **c,** Schematic distinctions among algebraic attainment, independent QM closure, and physical realizability. The QM endpoint is illustrative, and the harmonic and nonlinear surfaces are mathematical models rather than molecular calculations.

## Reproduction and visual check

Run `python figure1_plot_final.py` with NumPy, pandas and Matplotlib installed. The script imports the shared `../isr_plot_style.py` and reads `../Figure_2/fig1_geometry.csv`. It writes a 600 dpi PNG and vector PDF and editable-text SVG. The resulting PNG was opened at its full 4254 × 3720 pixel resolution and inspected at 180 mm width (300 dpi resampling); the final layout was inspected at print size. Figures 2–5 and original research files were not modified.
