"""Tabulate dispositions and assemble batches from the reviewed dossiers."""
from collections import Counter
import csv
import json
from pathlib import Path

from phase2_search import ROOT


def read_ledger(name):
    place = ROOT/f"{name}.jsonl"
    return list(map(json.loads, place.read_text().splitlines())) if place.exists() else []


def disposition(row, catalogue, followup, ready, dossier_checks):
    if row.get("error"):
        return "unsearched", row["error"]
    modes = [kind for kind in ("eclipse", "smooth") if row[kind]["status"] == "review"]
    if not modes:
        return "below screen", f"{row['smooth']['reason']}. {row['eclipse'].get('detail','eclipse repeat rule')}"
    if row["TICID"] in ready:
        return "dossier ready", ", ".join(modes)
    if catalogue is None:
        return "catalogue pending", ", ".join(modes)
    if catalogue["status"] == "known":
        return "already reported", ", ".join(modes)
    if catalogue.get("gaia", {}).get("phot_variable_flag") == "POSSIBLE":
        checked = followup["status"] if followup else "pending image check"
        return "previously suspected by Gaia", checked
    if catalogue["status"] != "needs replication":
        return catalogue["status"], catalogue.get("reason", "")
    if followup is None:
        return "followup pending", ", ".join(modes)
    if followup["status"] == "dossier review":
        checks = dossier_checks.get(row["TICID"], [])
        reason = ". ".join(r.get("reason", "") for r in checks if r.get("reason"))
        if any(text in reason for text in ("prior report", "already has a variable", "Gaia DR3 lists")):
            return "already reported", reason
        return ("dossier check not passed", reason) if checks else ("dossier pending", ", ".join(modes))
    return followup["status"], ". ".join(f"{k}: {followup[k]['status']}" for k in modes if k in followup)


def by_target(rows):
    return {r["TICID"]:r for r in rows}


def main():
    sample = read_ledger("sample")
    cats = by_target(read_ledger("catalogue_review"))
    followups = by_target(read_ledger("followup"))
    review_path = ROOT/"dossier_review.json"
    dossier_review = json.loads(review_path.read_text()) if review_path.exists() else []
    ready = {r["TICID"]:r for r in dossier_review if r["status"] == "dossier ready"}
    dossier_checks = {}
    for r in dossier_review:
        dossier_checks.setdefault(r["TICID"], []).append(r)
    ordered = sorted(ready.values(), key=lambda r: (-r["n_sectors"], -r["weakest_pixel_margin"],
                                                    r["largest_offset_pixels"]))
    counters = {}
    columns = ("tic","sector","smooth","eclipse","status","reason","data_url","sha256","bytes")
    with (ROOT/"target_dispositions.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        for r in sample:
            tic, sector = r["TICID"], r["SECTOR"]
            status, reason = disposition(r, cats.get(tic), followups.get(tic), ready, dossier_checks)
            counters.setdefault(sector, Counter())[status] += 1
            writer.writerow({"tic":tic,"sector":sector,"smooth":r.get("smooth",{}).get("status",""),
                             "eclipse":r.get("eclipse",{}).get("status",""),"status":status,
                             "reason":reason,"data_url":r["url"],"sha256":r.get("sha256",""),
                             "bytes":r.get("bytes","")})
    totals = sum(counters.values(), Counter())
    outcomes = Counter()
    screened = [r for r in sample if not r.get("error")]
    for r in screened:
        modes = tuple(k for k in ("eclipse","smooth") if r[k]["status"]=="review")
        if modes:
            outcomes[" and ".join(modes)] += 1
    followup_outcomes = Counter()
    for case in followups.values():
        for mode in ("eclipse","smooth"):
            if mode in case:
                followup_outcomes[case[mode]["status"]] += 1
    (ROOT/"counts.json").write_text(json.dumps({"overall":totals, "by_sector":counters,
                                                 "review_signals_by_mode":outcomes,
                                                 "followup_mode_outcomes":followup_outcomes,
                                                 "new_queue":ordered}, indent=2)+"\n")

    initial = [{"dossier": "VSX%20submission.md", "TICID":440006557, "name":"BD+45 19",
                "period":.051937, "amplitude":.0024,
                "remarks":"TESS Sectors 17, 57 and 84 show a 0.051937 d cycle. "
                "Full TESS amplitude 0.0024 mag in Sectors 57 and 84. Longer exposures explain part "
                "of the smaller Sector 17 amplitude. Image cutouts locate the signal at BD+45 19."}]
    first = initial[0]
    header = (
        "# VSX submission queue\n\n"
        "**Sure.** The queue starts with BD+45 19 because of its three observing sectors, two "
        "sets of images with the strongest signal and a reported neighbour tested directly. "
        "The rest are ranked by the number of sectors whose images favour the target, then "
        "by how decisively the closest alternate source fits worse, then by how closely the map "
        "matches the target. No entry has been submitted. The signed in account holder submits the "
        "first ranked entry by itself. The remaining entries follow after approval, with up to "
        "five entries per week. [AAVSO policy](https://aavso.org/blog/ai-and-vsx/)\n")
    def worksheet(rank, obj):
        name = obj.get("name", f"TIC {obj['TICID']}")
        return (f"### {rank}. {name}\n\n"
                f"**Sure.** Period {obj['period']:.7f} day. Full amplitude "
                f"{obj['amplitude']:.4f} magnitude in TESS. "
                f"[Submission fields and evidence]({obj['dossier']})\n\n"
                f"**Sure · Suggested remarks.** {obj['remarks']}\n\n")

    sections = [header, "\n## First submission\n\n", worksheet(1, first)]
    for start in range(0, len(ordered), 5):
        sections.append(f"## Batch {start//5+1} after first approval\n\n")
        sections.extend(worksheet(rank, item)
                        for rank, item in enumerate(ordered[start:start+5], start+2))
    Path("VSX queue.md").write_text("".join(sections).rstrip()+"\n")


if __name__ == "__main__":
    main()
