"""Assemble the replay input table (P2_AMENDMENT_1 section 7) from the completed screen. Zero QM; no scoring logic.
Written after the screen (post-freeze helper): it only collects measured costs and observed endpoints for the frozen p2_replay.py.
  cost_t1 = all Tier-1 neutral units of the candidate (G0 ledger for the 8 probes, incl. the L09 tautomer checks; P2 ledger otherwise)
  cost_t2 = all its T2 cation units (P2 ledger); Hessians are not part of Tier 1+2 and are excluded
  EP1 = APPARENT_TARGET_MET, EP2 = E1_CANDIDATE_UNCERTIFIED; invalid/failed -> valid False, N_par None, no endpoints
Usage: p2_replay_input.py  -> run/REPLAY_INPUT_T.json, run/REPLAY_INPUT_PROJ.json"""
import json
from pathlib import Path

P2 = Path(__file__).resolve().parents[1]
ROOT = P2.parents[1]


def ledger(p):
    return [json.loads(l) for l in Path(p).read_text().splitlines()]


def main():
    res = json.loads((P2 / "run/P2_RESULTS.json").read_text())["candidates"]
    g0 = ledger(ROOT / "stage30/g0/run/ledger.jsonl")
    p2 = ledger(P2 / "run/ledger.jsonl")
    cp = json.loads((ROOT / "stage30/COST_PROJECTION.json").read_text())["candidates"]
    T, proj = {}, {}
    for c, r in res.items():
        t1 = sum(x["alloc_core_h"] for x in g0 if x["uid"].startswith(c + "_")) + \
             sum(x["alloc_core_h"] for x in p2 if x["uid"].startswith(f"T1_{c}_"))
        t2 = sum(x["alloc_core_h"] for x in p2 if x["uid"].startswith(f"T2_{c}_"))
        valid = r.get("N_par") is not None
        T[c] = {"cost_t1": t1, "cost_t2": t2, "valid": valid, "N_par": r.get("N_par") if valid else None,
                "dtheta_par": r.get("dtheta_par"), "EP1": r.get("class") == "APPARENT_TARGET_MET",
                "EP2": r.get("flag") == "E1_CANDIDATE_UNCERTIFIED", "class": r.get("class")}
        proj[c] = {"t1": cp[c]["tier1"], "t2": cp[c]["tier2"]}
    (P2 / "run/REPLAY_INPUT_T.json").write_text(json.dumps(T, indent=1))
    (P2 / "run/REPLAY_INPUT_PROJ.json").write_text(json.dumps(proj, indent=1))
    print(json.dumps({c: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in t.items()} for c, t in T.items()}, indent=0))


if __name__ == "__main__":
    main()
