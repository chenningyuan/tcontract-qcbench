#!/usr/bin/env python3
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "corpus-index.csv"
OUTPUT = ROOT / "data" / "methods.js"

FACTORED_ROUTES = {"RI/DF", "GDF", "CD", "CD+RI"}
RESTRICTED_CORPORA = {
    "pbc_r_ri_bse_corpus",
    "pbc_rccsd_corpus",
    "pbc_rccsd_t_corpus",
    "pbc_r_ri_gw_corpus",
    "pbc_r_ri_gdf_hf_corpus",
    "rccsd_corpus",
    "ccsd_gradient_corpus",
    "rccsd_t_corpus",
    "ea_eomrccsd_corpus",
    "ip_eomrccsd_corpus",
    "ri_rhf_corpus",
    "ri_rhf_gradient_corpus",
    "ri_jk_response_corpus",
    "df_tdhf_corpus",
}
RELATIVITY = {
    "non-rev": ("Non-relativistic", -1),
    "rev": ("Relativistic", 1),
}
PERIODICITY = {
    "molecule": ("Molecular", -1),
    "periodic": ("Periodic (PBC)", 1),
}
# The shared CD+RI AO->MO setup applies to both relativity classes; it is drawn
# at the relativistic + periodic corner and marked as shared in the payload.
SHARED_RELATIVITY = ("Relativistic (shared)", 1)
DISPLAY_OVERRIDES = {"cd_ri_ao2mo_corpus": "k-CD+RI AO→MO setup"}


def method_label(row):
    parts = []
    if row["corpus"] in RESTRICTED_CORPORA:
        parts.append("r")
    if row["periodicity"] == "periodic":
        parts.append("k")
    if row["route"] != "direct":
        parts.append(row["route"])
    parts.append(row["method"])
    return "-".join(parts)


def main():
    with SOURCE.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    methods = []
    excluded = []
    for row in rows:
        if row["relativity"] != "shared" and row["relativity"] not in RELATIVITY:
            excluded.append({
                "corpus": row["corpus"],
                "reason": "Relativity class not mapped; not assigned to an octant.",
                "cases": int(row["cases"]),
            })
            continue
        if row["periodicity"] not in PERIODICITY:
            excluded.append({
                "corpus": row["corpus"],
                "reason": "Shared AO→MO setup; not assigned to a binary relativity/system octant.",
                "cases": int(row["cases"]),
            })
            continue
        if row["route"] != "direct" and row["route"] not in FACTORED_ROUTES:
            raise ValueError(f"Unknown ERI route: {row['route']}")

        factored = row["route"] in FACTORED_ROUTES
        if row["relativity"] == "shared":
            relativity_label, x = SHARED_RELATIVITY
        else:
            relativity_label, x = RELATIVITY[row["relativity"]]
        periodicity_label, y = PERIODICITY[row["periodicity"]]
        if row["dtype"] not in {"f64", "c64"}:
            raise ValueError(f"Unknown orbital dtype: {row['dtype']}")
        methods.append({
            "corpus": row["corpus"],
            "suite": row["suite"],
            "dtype": row["dtype"],
            "dir": row["dir"],
            "method": row["method"],
            "displayName": DISPLAY_OVERRIDES.get(row["corpus"], method_label(row)),
            "shared": row["relativity"] == "shared",
            "restricted": row["corpus"] in RESTRICTED_CORPORA,
            "orbitalLabel": "Real orbitals (f64)" if row["dtype"] == "f64" else "Complex orbitals (c64)",
            "cases": int(row["cases"]),
            "sources": row["sources"],
            "hamiltonian": row["hamiltonian"],
            "representation": row["representation"],
            "route": row["route"],
            "relativity": row["relativity"],
            "relativityLabel": relativity_label,
            "periodicity": row["periodicity"],
            "periodicityLabel": periodicity_label,
            "eri": "factored" if factored else "non-factored",
            "eriLabel": "Factored ERIs" if factored else "Non-factored ERIs",
            "x": x,
            "y": y,
            "z": 1 if factored else -1,
        })

    cells = Counter((m["x"], m["y"], m["z"]) for m in methods)
    payload = {
        "source": "data/corpus-index.csv",
        "methodCount": len(methods),
        "caseCount": sum(m["cases"] for m in methods),
        "occupiedCellCount": len(cells),
        "methods": methods,
        "excluded": excluded,
    }
    OUTPUT.write_text(
        "window.CORPUS_DATA = " + json.dumps(payload, indent=2, ensure_ascii=False) + ";\n",
        encoding="utf-8",
    )
    print(f"Wrote {len(methods)} methods, {payload['caseCount']} cases, {len(cells)} occupied cells to {OUTPUT}")


if __name__ == "__main__":
    main()
