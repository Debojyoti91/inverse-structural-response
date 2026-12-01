# Matched selector protocol

The experiment isolates **selection of a structural coordinate**, with common setting calibration, constrained neutral relaxation and independent vertical-IP verification. It does not compare distinct unconstrained geometry optimizers. All algorithms see the same reference and the same permitted candidate set; the exact selected candidates are fixed before validation.

## Methods and information

| Method | Selection rule | Selection information | Delivery information /cost |
|---|---|---|---|
| A. ISR-informed | Maximize retention r over the frozen candidates | R0, g_IP, neutral H, Wilson rows | Common H/g calibration plus clamp optimization and verification |
| B. Normalized gradient | Maximize squared property coupling to a unit Cartesian-norm coordinate direction | R0/geometry, masses, g_IP, Wilson rows; no stiffness required for selection | Same common H/g calibration; therefore this delivery study is not Hessian-free end to end |
| C. Chemistry-FG | Carbonyl in acrolein; triple bond in vinylacetylene | Structural functional-group rule fixed in Phase I | Same calibrated clamp/verification |
| D. Conventional compliance | Independent constrained quadratic KKT/compliance calculation with identical H/g and coordinates | Same information as A | Must reproduce A's predictions and choices; no separate duplicate QM |
| Chemistry alternative, sensitivity only | Carbonyl in acrolein; alkene bond in vinylacetylene | A second defensible structural priority rule, frozen here | Uses existing panel candidates; no new QM unit |

The chemistry-FG heuristic is not uniquely dictated by chemistry. In particular a chemist could select the alkene rather than the alkyne in vinylacetylene. The alternative records that reasonable choice as a tie with ISR there. Neither chemistry definition may be changed or chosen as “the baseline” after its outcomes are known. Its nonselected alternatives are **unranked**, not assigned a fabricated chemical ordering.

## Frozen rankings over the four candidate families

| Parent | A /D, highest retention first | B, normalized gradient first | C first choice | Chemistry alternative first choice |
|---|---|---|---|---|
| Acrolein | ISR, GRADIENT, CONTROL, CHEMISTRY | GRADIENT, ISR, CHEMISTRY, CONTROL | CHEMISTRY | CHEMISTRY |
| Vinylacetylene | ISR, GRADIENT, CHEMISTRY, CONTROL | GRADIENT, ISR, CHEMISTRY, CONTROL | CHEMISTRY | ISR |

Rankings are sign-independent in this first-order scalar model. Both signs are still independently evaluated because nonlinear response can be asymmetric. There is no fallback to the second candidate if the first fails the target. Full ranks remain descriptive and can support secondary complete-panel ordering analyses, not free extra acquisition attempts.

The gradient score uses M=NᵀN and s=(JᵀM⁻¹b)²/(bᵀM⁻¹b). A normal-mode basis need not be computed by an electronic Hessian to represent this rigid-motion-free geometric tangent space; R0 and masses suffice. The stored N is only the convenient archived representation. Rescaling a coordinate or changing an invertible basis with consistent metric transformations cannot create a selection difference. A mass-weighted gradient variant is a sensitivity check, not silently substituted for Cartesian normalization.

## Equivalence control

For each displaced clamp, D solves min ½qᵀKq subject to bᵀq=Δc* by an independent KKT solve. It reproduces q=dK⁻¹b/(JᵀK⁻¹b), and hence the same harmonic energy and first-order target response, to numerical precision. In the unrestricted electronic-constraint problem, both A and D give q=dK⁻¹J/(JᵀK⁻¹J). Candidate ranks in `FROZEN_PREDICTIONS.csv` therefore assign D=A by construction, with independent numerical reconstruction recorded as a consistency check.

Any A/D discrepancy blocks the calculation as a definition/implementation problem. A/D ties cannot be promoted to a scientific advantage, nor can conventional methods be denied the same factorization, gradient or Hessian reuse. The evaluator maps them to the same physical outcomes without doubling completed targets or core-hour spend.

## Nonlinear QM reference and costs

A genuine full nonlinear IP-constrained optimizer would minimize E_N(R) subject to I_v(R)=I_v(R0)+d in a declared nuclear space, with the same state/accuracy gates and fair warm starts. It is not the same as optimizing E_N under the geometric distance clamp and measuring IP afterward. It is excluded from the minimum pilot because it does not answer which of the **four** selected clamp families performs best and has no matched IP-target timing record here.

Archived vinylacetylene CCO under a gap target with IP held fixed provides nonlinear-optimizer context only. The earlier pooled CCO 8/9 versus ISR 7/9 evidence remains unchanged. It does not provide a new IP-target minimum. No global or unrestricted energy optimality follows from the panel oracle.

For selection, B/C require less initial information than A/D. For this reused-input experiment, however, common derivative inputs are sunk and all delivered clamp states use them. Report actual total experimental cost and a clearly labeled deployment replay separately. Neither a cheap formula nor exclusion of the historical derivative setup from incremental spend establishes a cold-start or amortized efficiency advantage. All state checks, failed attempts, references, replicas and allocation time remain in the campaign ledger.
