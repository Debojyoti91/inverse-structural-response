# Stage 31 — Release 1 sleep-accounting correction (dated record; no Release-1 file modified)

Written 2026-10-22, after Release 1 and before any Release-2 QM.

**Data.**
- `run/release2/R1_SLEEP_CORRECTION.json`, produced by `tools/r1_sleep_correction.py`.
- The raw pmset lines of 2026-10-22, archived at `run/release2/pmset_2026-10-22.log` (pmset logs rotate).

**Not modified.**
- `run/pilot/ledger.jsonl` (109 rows; SHA-256 recorded in the JSON);
- `RELEASE1_REPORT.md` and `RELEASE1_REPORT.json`;
- `RELEASE1_EXECUTION.md` (frozen under R1/R1-B2);
- `isr31/cost.py` (frozen).

## 1. Defect

`isr31/cost.py` `SLEEP_RE = (Sleep|Wake|DarkWake)\s+` also matches the `Wake Requests` line that pmset writes 1–2 s after every `Sleep` line.
- Every sleep interval therefore closed after 1–2 s.
- Over the Release-1 window, the frozen parser attributes **0.03** allocated core-h to sleep.

The same days' lines carry pmset's own duration field ("Entering Sleep state … 92 secs"). Every interval recovered by the corrected parser equals that field (test P1).

## 2. Corrected parse (`isr31/ops2.py`, Release-2 operational layer)

**Rules.**
- The event type is the full text before the tab and must equal `Sleep`, `Wake` or `DarkWake`.
- A sleep runs from `Entering Sleep state` to the next Wake/DarkWake line.
- `Entering DarkWake state` (Software Sleep on AC under caffeinate) is not a sleep. Units in that 12:19–12:54 window ran at CPU/wall 3.78–3.81.

**Release-1 units that overlap sleep** (15:46:34–16:20:15: lid closed on battery, Clamshell Sleep, then Maintenance Sleeps with about 45 s dark wakes):

| Unit | Sleep overlap, corrected (s) | Frozen parser (s) | Wall (s) | CPU/wall (of 4) |
|---|---|---|---|---|
| T2_Q06_N3_s1 | 839 | 7 | 1150 | 0.86 |
| T2_Q06_N1_s1 | 840 | 8 | 1169 | 0.90 |
| T2N_Q07 | 844 | 7 | 1065 | 0.64 |
| T2_Q07_N3_s1 | 380 | 5 | 692 | 1.50 |

**Allocated core-h charged during sleep: 3.226 corrected, against 0.03 from the frozen parser.**

## 3. What changes and what does not

**The binding total stays 65.895 allocated core-h.**
- Allocated wall × threads was binding during Release 1 and remains binding. Accounting over-charges and never under-charges.
- The sleep-free figure, 65.895 − 3.226 = **62.67**, is informational only. It is never substituted for the ledger value.
- The Release-1 report (§7) already used this corrected parse. Its helper `run/pilot/report/sleep_fix.py` depended on a scratch file from that session. The figures are now reproduced independently by `ops2` in the Release-2 preflight (check `R1_sleep_overlap_reproduced_by_ops2`).

**R1-B2 justification (already noted in the Release-1 report §7.2; restated here as the dated correction).**
- The "Q06 slow SCF" factors used for the T06 cation bound (stability ×10.75, SP ×30.09) were sleep-inflated timings, not chemistry.
- The bound was conservative for the wrong reason. Its only effect was a 6-minute serialisation of one T06 unit.
- No result, criterion or classification is affected.

**In Release 2:**
- the corrected parser is used for sleep reporting;
- clean (CPU/wall ≥ 3.0) units only calibrate the launch guard, so the sleep-affected Q06 cations do not;
- the launch gate refuses new launches on battery with the lid closed.
