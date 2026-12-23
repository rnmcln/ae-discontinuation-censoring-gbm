"""Counts, proportions and Wilson intervals for the reporting audit. Usage: python3 summarise_audit.py"""
import csv, math, statistics as st
from pathlib import Path
H = Path(__file__).resolve().parent
A = list(csv.DictReader((H / "audit_trials.csv").open(encoding="utf-8")))
def wilson(k, n, z=1.959964):
    if n == 0: return ("", "")
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n))/d; h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))/d
    return round(100*(c-h), 1), round(100*(c+h), 1)
rows = []
def add(group, level, item, k, n):
    lo, hi = wilson(k, n); rows.append(dict(group=group, level=level, item=item, n=k, denominator=n, percent=round(100*k/n, 1) if n else "", lower=lo, upper=hi))
def block(group, level, S):
    pos = [r for r in S if r["stop_category"] in ("Component stopped", "Complete regimen stopped")]
    cnt = [r for r in S if r["stop_n"] != ""]; kn = [r for r in S if r["status_unknown_n"] != ""]
    add(group, level, "Toxicity-related stop count reported", len(cnt), len(S))
    for c in ("No count identified", "No toxicity-related stop", "Component stopped", "Complete regimen stopped"): add(group, level, c, sum(r["stop_category"] == c for r in S), len(S))
    add(group, level, "Report: survival follow-up stated for all patients or after stopping", sum(r["report_followup"].startswith("Stated") for r in S), len(S))
    add(group, level, "Report: conditional statement", sum(r["report_followup"] == "Conditional" for r in S), len(S))
    add(group, level, "Vital status of the whole cohort derivable", len(kn), len(S))
    add(group, level, "Among trials with a toxicity stop: vital status after the stop documented", sum(r["status_after_toxicity_stop"] == "Documented" for r in pos), len(pos))
    add(group, level, "Among trials with a toxicity stop: censoring at the stop documented", sum(r["censored_at_toxicity_stop"] == "Documented" for r in pos), len(pos))
    pr = [r for r in S if r["protocol_posted"] == "Yes"]
    add(group, level, "Protocol posted", len(pr), len(S))
    add(group, level, "Protocol: survival follow-up applies after a toxicity stop", sum(r["protocol_followup"] == "Yes" for r in pr), len(pr))
    add(group, level, "Same trials, report: follow-up stated", sum(r["report_followup"].startswith("Stated") for r in pr), len(pr))
block("All", "All trials", A); block("Search", "Systematic search only", [r for r in A if r["search"] == "Systematic"])
for g in ("setting", "modality", "period", "histology"):
    for l in sorted({r[g] for r in A}): block(g, l, [r for r in A if r[g] == l])
with (H / "audit_summary.csv").open("w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def desc(name, v): v = sorted(v); q = st.quantiles(v, n=4, method="inclusive"); return dict(quantity=name, trials=len(v), median=round(st.median(v), 2), q1=round(q[0], 2), q3=round(q[2], 2), minimum=round(v[0], 2), maximum=round(v[-1], 2))
P = [100*int(r["stop_n"])/int(r["stop_denominator"]) for r in A if r["stop_n"] != "" and r["stop_denominator"] and r["stop_scope"] == "regimen"]
Q = [100*int(r["stop_n"])/int(r["stop_denominator"]) for r in A if r["stop_n"] != "" and r["stop_denominator"]]
L = [100*int(r["status_unknown_n"])/int(r["status_cohort_n"]) for r in A if r["status_unknown_n"] != ""]
D = [desc("Complete regimen stopped for toxicity, % of cohort", P), desc("Any toxicity-related stop, % of cohort", Q), desc("Vital status unknown, % of cohort", L)]
for d, v in zip(D, (P, Q, L)): d["trials_at_or_above_10_percent"] = sum(x >= 10 for x in v); d["trials_at_or_above_20_percent"] = sum(x >= 20 for x in v)
with (H / "audit_distributions.csv").open("w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, fieldnames=list(D[0])); w.writeheader(); w.writerows(D)
for d in D: print(d)
for r in rows:
    if r["group"] in ("All", "Search"): print(r["level"][:10], "|", r["item"], r["n"], "/", r["denominator"], r["percent"], r["lower"], r["upper"])
