"""Download ClinicalTrials.gov records and posted protocols for the audited trials.
Usage: python3 fetch_registry.py [output folder]. Writes registry_flow.csv (participant flow)."""
import csv, json, sys, urllib.request
from pathlib import Path
H = Path(__file__).resolve().parent; O = Path(sys.argv[1] if len(sys.argv) > 1 else H / "registry"); O.mkdir(parents=True, exist_ok=True)
get = lambda u: urllib.request.urlopen(u, timeout=120).read()
rows = []
for r in csv.DictReader((H / "registry_ids.csv").open()):
    n = r["nct_id"]; f = O / f"{n}.json"
    if not f.exists(): f.write_bytes(get(f"https://clinicaltrials.gov/api/v2/studies/{n}"))
    j = json.loads(f.read_bytes())
    for d in j.get("documentSection", {}).get("largeDocumentModule", {}).get("largeDocs", []):
        g = O / f"{n}_{d['filename']}"
        if d["typeAbbrev"] != "ICF" and not g.exists(): g.write_bytes(get(f"https://cdn.clinicaltrials.gov/large-docs/{n[-2:]}/{n}/{d['filename']}"))
    for p in j.get("resultsSection", {}).get("participantFlowModule", {}).get("periods", []):
        num = lambda x: sum(int(a.get("numSubjects") or 0) for a in x)
        for m in p.get("milestones", []): rows.append([r["trial_id"], n, p["title"], "milestone", m["type"], num(m.get("achievements", []))])
        for w in p.get("dropWithdraws", []): rows.append([r["trial_id"], n, p["title"], "not completed", w["type"], num(w.get("reasons", []))])
with (H / "registry_flow.csv").open("w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["trial_id", "nct_id", "period", "kind", "category", "n"]); w.writerows(rows)
