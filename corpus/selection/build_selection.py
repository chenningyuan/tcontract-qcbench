#!/usr/bin/env python3
"""Build `selection.csv`: apply the selection rules of `../selection_rules.md` §3 to the pool.

Everything is computed from the `cases.csv` of every corpus in `../corpus_index.csv` and from the
reference extents declared below. Nothing is measured and no timing is read.

    Step 1  cost of every pool row: MACs, bytes, footprint, peak, arithmetic intensity   (§3.1)
    Step 2  work share and footprint share within each method                           (§3.2)
    Step 3  declared pairs; both rows selected                                         (§3.3)
    Step 4  dominant rows: two walks per method, 2 % / 80 %                             (§3.4)
    Step 5  one row per family                                                         (§3.5)
    Step 6  one signature row per execution class that has none                        (§3.6)
    Step 7  tier label by peak memory and ZQCBench per-call MACs                      (§3.7)
    Step 8  the table                                                                  (§3.8)
    Step 9  what a correct selection satisfies, asserted before anything is written    (§3.9)

The execution class of §1 is read off the row itself. A tensor's contiguous blocks are its runs of
same-role indices in the order the row writes them, capped at 3. Rows of one share are ordered by the
tie-breaks of step 5, and step 6 visits the classes in label order.

A label that occurs in one operand only (`S` in the class) is summed inside that operand, so the row
is not a plain binary contraction. It keeps its line and is never selected, and a class made only of
such rows asks for no signature row.

    python build_selection.py            write selection.csv beside this file
    python build_selection.py --check    exit with 1 if selection.csv is not what this builds
"""

import csv
import io
import itertools
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CORPUS = HERE.parent
OUT = HERE / "selection.csv"

# --------------------------------------------------------------------------- declared inputs
# The limits of §3.4 and the tier line of §3.7.
DOMINANT_MIN_SHARE = 0.02
DOMINANT_STOP = 0.80
TIER1_BELOW = 48 * 1024 ** 3
ZQCBENCH_TIER1_MAC_BELOW = 10**11
BYTES_PER_ELEMENT = {"f64": 8, "c64": 16}

# Reference extents of §2 and §4 of the rules file, one per reference system.
REFERENCE = {
    "real": dict(o=25, v=120, ao=145, naux=418),                # §4.1
    "x2camf": dict(o=50, v=302, ao=185, naux=897, nso=352),    # §4.2, DIRAC, Dyall v2z (decision of 2026-12-01)
    # §4.2, PySCF, spinor family, Dyall v2z (decision of 2026-12-08); naux is def2-universal-JKFIT,
    # the exchange-fitting basis the corpus's paper requires (Weigend 2008), 470 functions here
    "ghf": dict(o=50, v=302, ao=176, naux=470, nso=352),
    "pyscf_spatial": dict(o=25, v=151, ao=176),                 # §4.2, PySCF, spatial family, Dyall v2z
    "periodic": dict(o=4, v=54, ao=58, naux=168, nk=27),        # §4.4 (3x3x3 Gamma mesh)
}
# The reference system each corpus runs on. A corpus that is not listed runs on the real one.
SYSTEM = {
    "cd_x2camf_ccsd_corpus": "x2camf",
    "cd_x2camf_ccsd_t_corpus": "x2camf",
    "cd_x2camf_eom_ccsd_corpus": "x2camf",
    "complex_ri_ghf_gks_corpus": "ghf",
    "somf_cpscf_corpus": "pyscf_spatial",
    "complex_jk_response_corpus": "pyscf_spatial",
    "pbc_r_ri_bse_corpus": "periodic",
    "pbc_r_ri_gw_corpus": "periodic",
    "pbc_r_ri_gdf_hf_corpus": "periodic",
    "cd_ri_ao2mo_corpus": "periodic",
    "pbc_rccsd_corpus": "periodic",
    "pbc_rccsd_t_corpus": "periodic",
}
# §4.4: the two periodic corpora with direct integrals have no auxiliary basis.
NO_AUXILIARY = {"pbc_rccsd_corpus", "pbc_rccsd_t_corpus"}

# §3.2 / §4.4: remaining outer-loop call multiplicities of the periodic paper routes at the
# 3x3x3 Gamma-centred diamond reference (nk = 27; PySCF KRGWAC default nw = 100, nw_sigma = nw + 1).
# Non-periodic corpora execute one call per listed binary (calls = 1).
GW_NW = 100


def _kccsd_t_calls(mesh=(3, 3, 3)):
    """Exact paper_kccsd_t_rhf call counts on a uniform Gamma-centred k-mesh."""
    kpts = list(itertools.product(*(range(n) for n in mesh)))
    nk = len(kpts)
    add3 = lambda a, b, c: tuple((kpts[a][d] + kpts[b][d] + kpts[c][d]) % mesh[d] for d in range(3))
    abc_by_sum = Counter()
    for ka in range(nk):
        for kb in range(ka + 1):
            for kc in range(kb + 1):
                abc_by_sum[add3(ka, kb, kc)] += 1
    ijk_w_by_sum = Counter()
    for ki in range(nk):
        for kj in range(nk):
            for kk in range(nk):
                n_distinct = 1 if ki == kj == kk else (3 if ki == kj or kj == kk or ki == kk else 6)
                ijk_w_by_sum[add3(ki, kj, kk)] += 6 * n_distinct
    n_triples = sum(abc_by_sum.values())
    n_pw = nk**2 * n_triples
    n_v = 6 * nk * n_triples
    n_w = sum(cnt * ijk_w_by_sum[s] for s, cnt in abc_by_sum.items())
    return {
        "T.connected.virtual": n_w,
        "T.connected.occupied": n_w,
        "T.disconnected": n_v,
        "T.energy.pw_rw": n_pw,
    }


def _periodic_calls(nk, nw):
    return {
        "cd_ri_ao2mo_corpus": {
            "df.mo_occ_left": nk**2,
            "df.mo_vir_left": nk**2,
            "df.mo_oo_right": nk**2,
            "df.mo_ov_right": nk**2,
            "df.mo_vo_right": nk**2,
            "df.mo_vv_right": nk**2,
        },
        "pbc_r_ri_gdf_hf_corpus": {
            "density.occupied": nk,
            "coulomb.aux_density": 1,
            "coulomb.matrix": 1,
            "exchange.matrix": nk,
            "energy.hcore": 1,
            "energy.coulomb": 1,
            "energy.exchange": 1,
        },
        "pbc_r_ri_gw_corpus": {
            "response.polarizability": nk * nw,
            "screened.left": nk * nw,
            "sigma.contract": nk**2 * nw,
            "sigma.green": nk**2 * nw * (nw + 1),
            "sigma.exchange": nk,
        },
        "pbc_r_ri_bse_corpus": {
            "response.static": nk,
            "screened.left": nk,
            "screened.right": nk,
            "bse.coulomb": 1,
            "bse.screened_left": nk,
            "bse.screened": nk**2,
            "bse.sigma": 1,
        },
        "pbc_rccsd_corpus": {
            "tau.t1_outer": 4,
            "fki.tau": nk,
            "fac.tau": nk,
            "fkc.t1": 1,
            "lki.fock_t1": nk,
            "lki.w": 1,
            "lac.fock_t1": nk,
            "lac.vovv": 1,
            "woooo.t1": 2 * nk,
            "woooo.tau": nk,
            "wvvvv.t1": 2 * nk,
            "wvoov.t1_virtual": nk,
            "wvoov.t1_occupied": nk,
            "wvoov.tau": nk,
            "wvoov.exchange": nk,
            "wvovo.t1_virtual": nk,
            "wvovo.t1_occupied": nk,
            "wvovo.tau": nk,
            "t2.vvvv": nk,
            "t2.virtual_dress": nk,
            "t2.occupied_dress": nk,
            "t2.lvv": nk,
            "t2.loo": nk,
            "t2.virtual": nk,
            "t2.occupied": nk,
            "t2.wvoov_exchange": nk,
            "t2.wvovo_exchange": nk,
            "t2.oooo": nk,
            "t2.wvoov_wvovo": nk,
            "energy.w": 1,
            "energy.t1_fov": 1,
            "t1.outer_sv": 1,
            "t1.outer_so": 1,
            "t1.fock_t1t1": nk,
            "t1.fvv": nk,
            "t1.foo": nk,
            "t1.fov_theta": 1,
            "t1.w": 1,
            "t1.svovv": nk,
            "t1.sooov": nk,
        },
        "pbc_rccsd_t_corpus": _kccsd_t_calls((3, 3, 3)),
    }


PERIODIC_CALLS = _periodic_calls(REFERENCE["periodic"]["nk"], GW_NW)

# §3.3: declared pairs, as (f64 corpus, f64 case, c64 corpus, c64 case, pair id, canonical owner).
# A shared signature is only a candidate; nothing is a pair until it is listed here.
PAIRS = []

COMPONENT = 3
STANDARD_PACKED = {
    "oroot": "o(o-1)/2", "osym": "o(o+1)/2",
    "vroot": "v(v-1)/2", "vsym": "v(v+1)/2",
    "ao_root": "ao(ao-1)/2",
}
# Domains that a reference system declares; anything else in `index_domains` is a packed pair domain.
BASE_DOMAINS = {"o", "v", "ao", "naux", "nso", "nk", "component"}

COLUMNS = [
    "record", "suite", "corpus", "case_id", "equation", "index_domains",
    "selected", "entry_reason", "represented_by", "pair", "owner", "calls",
    "work_share", "footprint_share",
    "macs", "m", "n", "k", "batch", "a", "b", "c", "footprint", "peak", "intensity",
    "class", "family", "tier",
]
SUITE_ORDER = {"f64": 0, "c64": 1}
STEPS = ("paired", "dominant", "signature")


# --------------------------------------------------------------------------- step 1: the cost of a row
def evaluate(expr, env):
    """Value of an extent formula such as `v(v-1)/2` or `ov(ov+1)(ov+2)/6`."""
    expr = expr.replace("^", "**").replace(" ", "")
    expr = re.sub(r"([A-Za-z0-9_)])\(", r"\1*(", expr)         # implicit multiplication
    expr = re.sub(r"\)([A-Za-z0-9_])", r")*\1", expr)
    assert re.fullmatch(r"[A-Za-z0-9_+\-*/().]+", expr), expr
    missing = set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", expr)) - set(env)
    assert not missing, (expr, missing)
    value = eval(expr, {"__builtins__": {}}, dict(env))         # arithmetic over the declared extents only
    assert float(value).is_integer(), (expr, value)
    return int(value)


def extents_of(row, base):
    """label -> extent in elements, from the row's own `pair_extents` where it has them."""
    env = dict(base)
    if "o" in base and "v" in base:
        env["ov"] = base["o"] * base["v"]                      # `ov` in a pair formula counts ov pairs
    doms = {}
    for part in row["index_domains"].split(","):
        if ":" in part:
            label, dom = part.split(":", 1)
            doms[label] = dom
    formulas = {}
    declared = (row.get("pair_extents") or "").strip()
    if declared not in ("", "—", "-"):
        for item in declared.split(","):
            label, expr = item.split("=", 1)
            formulas[label.strip()] = expr.strip()
    out = {}
    for label, dom in doms.items():
        if dom == "component":
            out[label] = COMPONENT
        elif label in formulas:
            out[label] = evaluate(formulas[label], env)
        elif dom in STANDARD_PACKED:
            out[label] = evaluate(STANDARD_PACKED[dom], env)
        else:
            assert dom in base, f"{row['case_id']}: no reference extent for domain {dom}"
            out[label] = base[dom]
        assert out[label] > 0, (row["case_id"], label)
    return out, doms


def cost_row(row, base, bytes_per_element):
    """§3.1 for one row. `role` maps each label to M (A and C only), N (B and C only), K (contracted),
    B (batch, in all three) or S (in one operand only: summed inside it, so the row is not a plain
    two-operand contraction)."""
    A, B, C = row["A_indices"], row["B_indices"], row["C_indices"]
    labels = list(dict.fromkeys(A + B + C))
    ext, doms = extents_of(row, base)
    role = {}
    for label in labels:
        in_a, in_b, in_c = label in A, label in B, label in C
        assert in_a or in_b, f"{row['case_id']}: label {label} occurs in the output only"
        role[label] = ("S" if in_a + in_b + in_c == 1 else "B" if in_a and in_b and in_c
                       else "K" if in_a and in_b else "M" if in_a else "N")
    elements = lambda T: math.prod(ext[label] for label in dict.fromkeys(T)) if T else 1
    macs = math.prod(ext[label] for label in labels)
    side = {R: [label for label in labels if role[label] == R] for R in ("M", "N", "K", "B", "S")}
    extent = lambda R: math.prod(ext[label] for label in side[R])
    m, n, k, batch = extent("M"), extent("N"), extent("K"), extent("B")
    a, b, c = (elements(T) * bytes_per_element for T in (A, B, C))
    if not side["S"]:                                         # every label is on exactly one side
        assert macs == m * n * k * batch, row["case_id"]
    footprint = a + b + c
    return {
        "macs": macs, "m": m, "n": n, "k": k, "batch": batch, "a": a, "b": b, "c": c,
        "footprint": footprint, "peak": footprint + c, "intensity": macs / footprint,
        "role": role, "ext": ext, "doms": doms, "side": side,
    }


# --------------------------------------------------------------------------- execution class and family
def blocks(role, T):
    """Contiguous blocks of a tensor: its runs of same-role indices in written order, capped at 3."""
    return min(len(list("".join(g) for _, g in itertools.groupby(role[label] for label in T))), 3) if T else 0


def execution_class(row, cost):
    """§1: GEMM-side fusion and batch, contiguous blocks, shape kind, packed extents. The suite carries the dtype."""
    side, A, B, C = cost["side"], row["A_indices"], row["B_indices"], row["C_indices"]
    extent = lambda R: math.prod(cost["ext"][label] for label in side[R])
    n_m, n_n, n_k, n_b = (len(side[R]) for R in ("M", "N", "K", "B"))
    if not C:
        kind = "dot product"
    elif n_k == 0:
        kind = "outer product"
    elif n_b:
        kind = "batched"
    elif extent("M") == 1 or extent("N") == 1:
        kind = "matrix-vector"
    else:
        kind = "GEMM"
    packed = sorted(dom for dom in cost["doms"].values() if dom not in BASE_DOMAINS)
    label = f"{kind} M{n_m} N{n_n} K{n_k}"
    if n_b:
        label += f" B{n_b}"
    if side["S"]:                                              # a label summed inside one operand
        label += f" S{len(side['S'])}"
    label += " blocks {}-{}-{}".format(*(blocks(cost["role"], T) for T in (A, B, C)))
    if packed:
        label += " packed " + "+".join(packed)
    return label


def family_key(row, cost):
    """§1: one contraction up to index order. The suite and the reference system are added by the caller."""
    role, doms = cost["role"], cost["doms"]
    part = lambda T: tuple(sorted((role[label], doms[label]) for label in dict.fromkeys(T)))
    return part(row["A_indices"]), part(row["B_indices"]), part(row["C_indices"])


# --------------------------------------------------------------------------- the pool
def read_pool():
    with open(CORPUS / "corpus_index.csv", newline="", encoding="utf-8") as fh:
        index = list(csv.DictReader(fh))
    pool = []
    for order, rec in enumerate(index):
        corpus, suite = rec["corpus"], rec["dtype"]
        base = dict(REFERENCE[SYSTEM.get(corpus, "real")])
        if corpus in NO_AUXILIARY:
            base["naux"] = 0
        with open(CORPUS / rec["dir"] / "cases.csv", newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                system = SYSTEM.get(corpus, "real")
                if system == "periodic":
                    assert corpus in PERIODIC_CALLS and row["case_id"] in PERIODIC_CALLS[corpus], (
                        f"Missing periodic call multiplicity for {corpus}/{row['case_id']}"
                    )
                    calls = PERIODIC_CALLS[corpus][row["case_id"]]
                else:
                    calls = 1
                pool.append({
                    "suite": suite, "corpus": corpus, "order": order,
                    "system": system, "calls": calls,
                    "case_id": row["case_id"], "sequence": int(row["sequence"]), "row": row,
                    "cost": cost_row(row, base, BYTES_PER_ELEMENT[suite]),
                })
    return pool


def rank(row):
    """Order of steps 5 and 6: work share, footprint share, `sequence`, corpus order, `case_id`."""
    return (-row["work_share"], -row["footprint_share"], row["sequence"], row["order"], row["case_id"])


def foot_rank(row):
    """The same order led by the footprint share, for the second walk of step 4."""
    return (-row["footprint_share"], -row["work_share"], row["sequence"], row["order"], row["case_id"])


def name(row):
    return f"{row['corpus']}/{row['case_id']}"


def tier_label(row):
    """Tier from peak memory and, for ZQCBench only, per-call MACs."""
    if row["cost"]["peak"] >= TIER1_BELOW:
        return "2"
    if row["suite"] == "c64" and row["cost"]["macs"] >= ZQCBENCH_TIER1_MAC_BELOW:
        return "2"
    return "1"


# --------------------------------------------------------------------------- steps 2 to 7, and the checks of step 9
def select(pool):
    """Fills the selection fields of every row. Returns the selected rows and the classes left without one."""
    # step 2: shares within each method (one corpus), weighted by outer-loop call multiplicity
    for key, share in (("macs", "work_share"), ("footprint", "footprint_share")):
        total = defaultdict(int)
        for row in pool:
            total[row["corpus"]] += row["calls"] * row["cost"][key]
        for row in pool:
            row[share] = (row["calls"] * row["cost"][key]) / total[row["corpus"]]

    by_corpus, by_case = defaultdict(list), {}
    for row in pool:
        by_corpus[row["corpus"]].append(row)
        by_case[(row["corpus"], row["case_id"])] = row
    taken = {step: set() for step in STEPS}
    is_taken = lambda row, step: id(row) in taken[step]

    # step 3: declared pairs
    for f64_corpus, f64_case, c64_corpus, c64_case, pair_id, owner in PAIRS:
        for corpus, case in ((f64_corpus, f64_case), (c64_corpus, c64_case)):
            row = by_case[(corpus, case)]
            taken["paired"].add(id(row))
            row["pair"], row["owner"] = pair_id, owner

    # step 4: dominant rows, one walk per share. A row that is not a plain binary contraction is never taken.
    for rows in by_corpus.values():
        for share, order in (("work_share", rank), ("footprint_share", foot_rank)):
            running = 0.0
            for row in sorted(rows, key=order):
                if row["cost"]["side"]["S"]:
                    continue
                if row[share] < DOMINANT_MIN_SHARE or running >= DOMINANT_STOP:
                    break
                taken["dominant"].add(id(row))
                running += row[share]

    # the families and the execution classes of the pool
    for row in pool:
        row["family_key"] = (row["suite"], row["system"]) + family_key(row["row"], row["cost"])
        row["class"] = execution_class(row["row"], row["cost"])
    in_family, in_class = defaultdict(list), defaultdict(list)
    for row in pool:
        in_family[row["family_key"]].append(row)
        in_class[(row["suite"], row["class"])].append(row)
    family_order = sorted(in_family, key=lambda k: (SUITE_ORDER[k[0]], k[1], str(k[2:])))
    for index, key in enumerate(family_order):
        for row in in_family[key]:
            row["family"] = f"{key[0]}.{index + 1:03d}"

    # step 5: one row per family; a row of a declared pair is never dropped
    selected = {id(row) for row in pool if is_taken(row, "paired")}
    for key in family_order:
        rows = [row for row in in_family[key] if is_taken(row, "dominant") and not is_taken(row, "paired")]
        if rows:
            selected.add(id(min(rows, key=rank)))
    selected_families = {row["family_key"] for row in pool if id(row) in selected}

    # step 6: one signature row per class that has none; a class that has no eligible row is recorded.
    # A class made only of rows that are not plain binary contractions asks for no row.
    recorded = []
    for suite, label in sorted(in_class, key=lambda k: (SUITE_ORDER[k[0]], k[1])):
        members = in_class[(suite, label)]
        if any(id(row) in selected for row in members) or all(row["cost"]["side"]["S"] for row in members):
            continue
        eligible = [row for row in members if row["family_key"] not in selected_families]
        if eligible:
            chosen = min(eligible, key=rank)
            selected.add(id(chosen))
            selected_families.add(chosen["family_key"])
            taken["signature"].add(id(chosen))
        else:
            recorded.append((suite, label, min(members, key=rank)))

    # the row that stands for each family that has a selected row
    keeper = {}
    for key in family_order:
        rows = [row for row in in_family[key] if id(row) in selected]
        if rows:
            plain = [row for row in rows if not is_taken(row, "paired")]
            keeper[key] = min(plain or rows, key=rank)

    for row in pool:
        row["selected"] = id(row) in selected
        row["entry_reason"] = "+".join(step for step in STEPS if is_taken(row, step)) if row["selected"] else ""
        row["represented_by"] = (name(keeper[row["family_key"]])
                                 if not row["selected"] and row["family_key"] in keeper else "")
        row["tier"] = "" if not row["selected"] else tier_label(row)
        row.setdefault("pair", "")
        row.setdefault("owner", "")

    # step 9: what a correct selection satisfies
    selected_rows = [row for row in pool if row["selected"]]
    per_family, per_class = defaultdict(list), defaultdict(list)
    for row in selected_rows:
        per_family[row["family_key"]].append(row)
        per_class[(row["suite"], row["class"])].append(row)
    for row in pool:
        assert row["selected"] == bool(row["entry_reason"]), name(row)
        if not row["selected"]:
            assert row["family_key"] not in keeper or row["represented_by"] == name(keeper[row["family_key"]]), name(row)
        else:
            assert row["tier"] == tier_label(row), name(row)
    for rows in per_family.values():
        assert sum(not is_taken(row, "paired") for row in rows) <= 1, [name(row) for row in rows]
    unselectable = {key for key, members in in_class.items() if all(row["cost"]["side"]["S"] for row in members)}
    assert set(in_class) - set(per_class) - unselectable == {(suite, label) for suite, label, _ in recorded}
    return selected_rows, [(suite, label, name(keeper[best["family_key"]])) for suite, label, best in recorded]


# --------------------------------------------------------------------------- step 8: the table
def table_lines(pool, recorded):
    lines = []
    for row in sorted(pool, key=lambda r: (SUITE_ORDER[r["suite"]], r["order"], r["sequence"])):
        cost = row["cost"]
        lines.append({
            "record": "row", "suite": row["suite"], "corpus": row["corpus"], "case_id": row["case_id"],
            "equation": row["row"]["equation"], "index_domains": row["row"]["index_domains"],
            "selected": "yes" if row["selected"] else "no", "entry_reason": row["entry_reason"],
            "represented_by": row["represented_by"], "pair": row["pair"], "owner": row["owner"],
            "calls": row["calls"],
            "work_share": f"{100 * row['work_share']:.4f}", "footprint_share": f"{100 * row['footprint_share']:.4f}",
            "macs": cost["macs"], "m": cost["m"], "n": cost["n"], "k": cost["k"], "batch": cost["batch"],
            "a": cost["a"], "b": cost["b"], "c": cost["c"],
            "footprint": cost["footprint"], "peak": cost["peak"],
            "intensity": f"{cost['intensity']:.4f}",
            "class": row["class"], "family": row["family"], "tier": row["tier"],
        })
    for suite, label, carrier in sorted(recorded, key=lambda r: (SUITE_ORDER[r[0]], r[1])):
        lines.append({"record": "class", "suite": suite, "class": label, "represented_by": carrier})
    return lines


def render(lines):
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=COLUMNS, lineterminator="\n", restval="")
    writer.writeheader()
    writer.writerows(lines)
    return buffer.getvalue()


def main(argv):
    pool = read_pool()
    selected_rows, recorded = select(pool)
    text = render(table_lines(pool, recorded))
    if "--check" in argv:
        current = OUT.read_text(encoding="utf-8") if OUT.exists() else None
        if current != text:
            print(f"{OUT.name} is not what the rule builds; run build_selection.py to rewrite it")
            return 1
        print(f"{OUT.name} is up to date: {len(selected_rows)} of {len(pool)} pool rows selected")
        return 0
    OUT.write_text(text, encoding="utf-8", newline="\n")
    for suite in SUITE_ORDER:
        rows = [row for row in selected_rows if row["suite"] == suite]
        print(f"{suite}: {len(rows)} of {sum(row['suite'] == suite for row in pool)} pool rows selected;"
              f" {dict(Counter(row['entry_reason'] for row in rows))};"
              f" tier {dict(sorted(Counter(row['tier'] for row in rows).items()))}")
    print(f"execution classes left without a row, recorded with the row that carries them: {len(recorded)}")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
