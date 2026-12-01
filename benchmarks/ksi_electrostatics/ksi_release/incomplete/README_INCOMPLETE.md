# INCOMPLETE: minimum-energy KSI–ISR extension (paused; not validated)

This directory keeps an extension that was **discontinued by decision on 2026-11-29**. It is **not part of the validated release** and must not be cited as evidence.

**State:**
- The stationary-reference optimization was paused after iteration 19 (`raw/opt_checkpoint.npz`). Its projected gradient was 1.5×10⁻³, against a threshold of 1.5×10⁻⁴, so it had **not converged**.
- No Hessian, field derivative, ISR prediction or endpoint exists.
- The relaxed cluster had moved to gas-phase H-bond lengths (Tyr16 O···O about 2.80 Å), so it is no longer the Wu–Boxer reference.
- The hashed protocol (`VALIDATION_PROTOCOL.json`), the tested ISR solvers (`scripts/me_isr.py`, which match SLSQP to 10⁻¹⁰) and the scope review (`SCOPE_REVIEW_AND_PAUSE.md`) are kept for future work.
