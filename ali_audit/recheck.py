#!/usr/bin/env python3
"""Ali COSMOS2025 recheck. Preserve the existing PM science gates.

Run from repository root after pip install -r requirements.txt; pip install -e .
Default: the two manuscript candidates. --all: all 45. --inventory-only: no CAL.
Expanded archive queries can include nearby non-covering pointings: gWCS
coverage, not a region-query hit, is the final coverage test.
"""
from __future__ import annotations
import argparse
import json
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--inventory-only", action="store_true")
    ap.add_argument("--radius", type=float, default=30.0)
    ap.add_argument("--output", default="results_ali_recheck")
    args = ap.parse_args()
    if not 3 <= args.radius <= 120:
        ap.error("--radius must be between 3 and 120 arcsec")
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    import pm86.archive as archive
    from defensible.exhaustive_pm import enumerate_all_pairs
    from defensible.cached_exhaustive_pm import run_candidate_cached

    cat = pd.read_csv(ROOT / "data/candidates_ali_cosmos2025_45.csv")
    if len(cat) != 45 or cat.candidate_id.nunique() != 45:
        raise ValueError("Unexpected Ali catalog")
    if not args.all:
        cat = cat[cat.candidate_id.isin([384271, 569254])]
        if len(cat) != 2:
            raise ValueError("Missing manuscript candidate")
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    summaries = []
    base_cfg = archive.CONFIG
    base_query = archive.query_candidate_inventory
    for row in cat.itertuples(index=False):
        cid, ra, dec = int(row.candidate_id), float(row.ra_deg), float(row.dec_deg)
        dest = out / f"candidate_{cid}"
        dest.mkdir(exist_ok=True)
        try:
            # Save all raw observations, including MIRI, NIRSpec and WFSS.
            # Their presence is NOT a second NIRCam direct-imaging epoch.
            blocks = []
            for radius in sorted({3.0, args.radius}):
                archive.CONFIG = replace(base_cfg, query_radius_arcsec=radius)
                raw = archive._query_region_with_retry(SkyCoord(ra*u.deg, dec*u.deg))
                df = archive._to_dataframe(raw)
                df.to_csv(dest / f"raw_inventory_{radius:g}arcsec.csv", index=False)
                if not df.empty:
                    blocks.append(df)
            archive.CONFIG = base_cfg
            raw = pd.concat(blocks, ignore_index=True) if blocks else pd.DataFrame()
            if not raw.empty:
                raw = raw.drop_duplicates("obsid").reset_index(drop=True)
                raw.to_csv(dest / "raw_inventory_union.csv", index=False)
                mask = raw.obs_collection.astype(str).str.upper().isin(["JWST","HST"])
                mask &= raw.dataproduct_type.astype(str).str.lower().eq("image")
                mask &= raw.dataRights.astype(str).str.upper().isin(["PUBLIC","","NAN","NONE"])
                inv = raw[mask].copy()
                inv["candidate_id"] = cid
                inv["candidate_ra_deg"] = ra
                inv["candidate_dec_deg"] = dec
                inv["filter_norm"] = inv.filters.map(archive.normalise_filter)
                inv["t_min_numeric"] = pd.to_numeric(inv.t_min, errors="coerce")
            else:
                inv = raw.copy()
            inv.to_csv(dest / "archive_inventory.csv", index=False)
            pairs = enumerate_all_pairs(inv)
            pd.DataFrame([{k:v for k,v in p.items() if k not in ("early","late")} for p in pairs]).to_csv(dest / "inventory_pairs.csv", index=False)
            nirc = inv[inv.instrument_name.astype(str).str.upper().str.contains("NIRCAM",na=False)] if not inv.empty else inv
            # Count candidate visit groups before physical detector checks.
            visits = archive._group_epochs(nirc) if not nirc.empty else []
            visit_times = [float(v["mjd"]) for v in visits]
            sensitivity = {f"visit_pairs_ge_{d}d":sum(b-a>=d for i,a in enumerate(visit_times) for b in visit_times[i+1:]) for d in (1,7,30)}
            diag = {"candidate_id":cid,"ra_deg":ra,"dec_deg":dec,
                    "n_nircam_inventory_rows":len(nirc),"n_inventory_visits":len(visits),
                    "inventory_visit_mjd":visit_times, "n_independent_pairs":len(pairs),
                    "query_radius_arcsec":args.radius, **sensitivity}
            (dest / "inventory_diagnostic.json").write_text(json.dumps(diag,indent=2))
            if args.inventory_only:
                result = {**diag, "classification":"INSUFFICIENT_DATA" if not pairs else "NOT_MEASURED",
                          "reason":"NO_INDEPENDENT_JWST_EPOCH_PAIR" if not pairs else "INVENTORY_ONLY"}
            else:
                # Reuse expanded inventory; keep all existing 30-day, DQ,
                # target S/N, registration and motion-significance gates.
                archive.query_candidate_inventory = lambda *_: inv.copy()
                result = run_candidate_cached(cid, ra, dec, out)
                result = {**diag, **result}
                # Surface infrastructure failures rather than treating them as
                # evidence of no movement; retain all pair-level diagnostics.
                qc = dest / "EPOCH_CACHE_QC.csv"
                if qc.exists():
                    q = pd.read_csv(qc)
                    errs = q.get("prepare_error",pd.Series(dtype=str)).dropna()
                    result["n_epoch_prepare_errors"] = int(len(errs))
                    if len(errs):
                        result["qc_warning"] = "Epoch preparation errors; inspect before interpretation"
                if (dest / "ALL_PAIR_RESULTS.csv").exists():
                    p = pd.read_csv(dest / "ALL_PAIR_RESULTS.csv")
                    if "classification" in p and "pm_status" in p:
                        m = p[p.pm_status.eq("PM_MEASURED")]
                        result["all_measured_classifications"] = ";".join(sorted(set(m.classification.dropna().astype(str))))
                        if len(set(m.classification.dropna())) > 1:
                            result["qc_warning"] = "Pair classifications differ; review all pairs before interpreting"
            result["inventory_hits_are_not_detector_coverage"] = True
        except Exception as exc:
            result = {"candidate_id":cid,"ra_deg":ra,"dec_deg":dec,
                      "classification":"ERROR","reason":f"{type(exc).__name__}: {exc}"}
        finally:
            archive.CONFIG = base_cfg
            archive.query_candidate_inventory = base_query
        (dest / "ali_recheck_summary.json").write_text(json.dumps(result,indent=2,default=str))
        summaries.append(result)
        pd.DataFrame(summaries).to_csv(out / "ALI_PM_RECHECK.csv",index=False)
        print(json.dumps(result,default=str),flush=True)
    if any(r["classification"] == "ERROR" for r in summaries):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
