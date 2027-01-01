"""Repeat the title/abstract searches in PRIOR-ART.md with public OpenAlex metadata.

Run python3 literature.py for keyword searches, or add --citing for citations.
Redirect stdout to a TSV file to keep the results.
The index changes over time. This emits candidates, never a novelty score.
"""

import csv
import json
import sys
import time
from urllib.parse import urlencode
from urllib.request import urlopen

QUERIES = (
    '"Abel inversion" AND (sampling OR "shell thickness" OR resolution)',
    '"Abel transform" AND (minimax OR "optimal sampling" OR "jump estimation" OR "sampling numbers")',
    '("Abel integral" OR "Abel equation") AND ("graded mesh" OR "optimal recovery" OR wavelets)',
    '("Riemann-Liouville" OR "fractional integral") AND Haar AND (sampling OR decay OR "series representations")',
    '("radial tomography" OR "spherically symmetric") AND ("optimal design" OR "ray placement" OR "adaptive sampling" OR "sampling strategy")',
    '("spherical shell" OR "hollow sphere") AND ("limb brightening" OR "chord length" OR "wall thickness")',
    '("interval piercing" OR "interval stabbing" OR "hitting intervals") AND (uncertainty OR greedy OR optimal)',
    '("adaptive sampling" OR "two-stage sampling") AND ("inverse regression" OR "jump estimation" OR "change-point")',
    '("sampling numbers" OR "optimal recovery") AND ("fractional integration" OR "weighted integration" OR "power weights" OR "weighted Sobolev")',
    '("multiscale detection" OR "multiscale scan" OR "scan statistics") AND (intervals OR "unknown location" OR wavelet)',
    '("relative error" AND "absolute error") AND ("logarithmic quantization" OR "logarithmic binning" OR "linear-logarithmic" OR "mixed error bound")',
    '("occultation" AND "tangent heights") AND ("vertical sampling" OR "optimal estimation" OR "altitude grid")',
    '("sparse sampling" OR "optimal sampling" OR "sample complexity") AND ("piecewise constant" OR "step functions") AND ("inverse problem" OR "finite rate of innovation")',
)


SEEDS = (
    "10.1214/ejp.v14-727",        # Ayache and Linde
    "10.1214/08-ejs204",          # Boysen and Munk
    "10.1214/17-aos1669",         # Proksch, Werner and Munk
    "10.1016/j.acha.2019.08.004", # Eftekhari et al.
    "10.1214/08-aos602",          # Lan, Banerjee and Michailidis
    "10.1364/ao.28.003183",       # Deutsch, Notea and Pal
)


def fetch(where, limit):
    params = urlencode({
        "filter": "to_publication_date:2026-12-13," + where,
        "per_page": limit,
        "select": "id,doi,title,publication_year",
    })
    with urlopen("https://api.openalex.org/works?" + params, timeout=30) as res:
        return json.load(res)


def main():
    if sys.argv[1:] == ["--citing"]:
        seeds = fetch("doi:" + "|".join(SEEDS), len(SEEDS))["results"]
        by_doi = {s["doi"].rsplit("doi.org/", 1)[1].lower(): s for s in seeds}
        requests = []
        for doi in SEEDS:
            record = by_doi[doi]
            print(doi, record["title"], file=sys.stderr)
            requests.append(("cites:" + record["id"].split("/")[-1], 100))
    elif len(sys.argv) == 1:
        requests = [("title_and_abstract.search:" + q, 50) for q in QUERIES]
    else:
        raise SystemExit("usage: python3 literature.py [--citing]")
    rows = {}
    for i, (where, limit) in enumerate(requests, 1):
        data = fetch(where, limit)
        print(i, len(data["results"]), "of", data["meta"]["count"], file=sys.stderr)
        for record in data["results"]:
            key = record["id"]
            if key not in rows:
                rows[key] = [[], record["publication_year"], record["title"], record["doi"] or key, key]
            rows[key][0].append(str(i))
        time.sleep(0.5)
    print(len(rows), "distinct OpenAlex IDs", file=sys.stderr)
    writer = csv.writer(sys.stdout, dialect="excel-tab", lineterminator="\n")
    writer.writerow(["queries", "year", "title", "link", "OpenAlex"])
    for ids, *row in rows.values():
        writer.writerow([",".join(ids), *row])


if __name__ == "__main__":
    main()
