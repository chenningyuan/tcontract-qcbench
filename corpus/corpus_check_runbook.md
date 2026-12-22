# Corpus check runbook — verify, rebuild, lint, sign off

**Status:** the operative procedure for checking a binary-contraction corpus
directory (`corpus/resource/real_corpus/**`,
`corpus/resource/complex_corpus/**`), written for the recheck of the existing
complex corpus. The builder reads this together with the format spec
[`cases_csv_format.md`](cases_csv_format.md); the spec says what a good
`cases.csv` is, this file says how to prove a corpus is good. Order matters:
Steps 1–5 (§2–§6) run in order per corpus, and no corpus is signed off with a
step skipped. File paths in this file are written relative to the repository
root — bare fragments such as `<group>/<corpus>/…` and `_common/…`
name the layout inside a corpus directory — and every command is run from the
repository root unless it `cd`s.

**Principle.** A corpus is checked by three independent bars, all machine-run
where possible:

1. **Numerics** — the paper route, evaluated, matches an independent
   reference (`verify_paper_route.py` → `validation.json`,
   `passed: true`).
2. **Coverage** — the verified route's literal einsums are exactly the
   corpus rows (`build_corpus.py`'s AST check; the CSV is regenerated, never
   patched).
3. **Schema** — the CSV obeys the format spec, row by row (the lint below,
   including literal einsum executability).

Papers select the binaries; references only certify. Never loosen a
tolerance to pass a bar — a numeric failure is a transcription bug until
proven otherwise.

---

## 0. Scope and inventory

The recheck's material is `corpus/resource/complex_corpus/`:

| Corpus | Group | Rows | Paper (source keys) | Numerical reference |
|---|---|---:|---|---|
| `pbc_rccsd_corpus` | general | 40 | Hirata et al., JCP 120, 2581 (2004) (`HPTB2004`) | synthetic momentum-conserving tensors; residual/energy vs PySCF pbc `kccsd` |
| `pbc_rccsd_t_corpus` | general | 4 | Ye & Berkelbach, JCTC 20, 8948 (2024) (`YB2024`) Eqs. (16), (S1)–(S3) | Gamma-mesh synthetic + physical fixtures vs PySCF pbc `kccsd_t`; multi-k sector weighting out of scope |
| `pbc_rccsd_t_corpus` | general | 4 | Ye & Berkelbach, JCTC 20, 8948 (2024) Eqs. (16), (S1)–(S3) | Gamma-mesh synthetic + physical fixtures vs PySCF pbc `kccsd_t` (multi-k sector weighting out of scope) |
| `somf_cpscf_corpus` | general | 9 | Glasbrenner et al., JCP 150, 024104 (2019) | direct PySCF `int2e`/`int2e_p1vxp1` vs explicit four-loop GVO expressions |
| `complex_jk_response_corpus` | general | 2 | Desmarais et al., JCTC (DOI 10.1021/acs.jctc.1c00460) | PySCF GHF/GKS J, K, response |
| `cd_ri_ao2mo_corpus` | ri_cd | 6 | Zhou et al., JCTC (DOI 10.1021/acs.jctc.4c01245) Eq. (43) | delegated: `checked_by` the BSE verifier |
| `cd_x2camf_ccsd_corpus` | ri_cd | 49 | JCTC (DOI 10.1021/acs.jctc.3c01236) Eqs. (6)–(9), Table 2 | synthetic + Dirac 26.1 fixtures |
| `cd_x2camf_ccsd_t_corpus` | ri_cd | 11 | same paper Eqs. (13)–(14) + Eq. (5) identity | synthetic + PySCF `gccsd_t` + Dirac 26.1 fixtures |
| `cd_x2camf_eom_ccsd_corpus` | ri_cd | 22 | same paper Eqs. (13)–(16) + Epifanovsky et al. | synthetic + PySCF (14 AO-ladder rows delegated to `cd_x2camf_ccsd_corpus`) |
| `complex_ri_ghf_gks_corpus` | ri_cd | 8 | DOI 10.1039/b717719d (2008) | PySCF GHF/GKS |
| `pbc_r_ri_bse_corpus` | ri_cd | 7 | Zhou et al. JCTC 4c01245 (response) | PySCF + independent eigenvalue check |
| `pbc_r_ri_gdf_hf_corpus` | ri_cd | 7 | arXiv 2607.28554 | PySCF pbc GDF-HF via `_common/periodic_reference.py` |
| `pbc_r_ri_gw_corpus` | ri_cd | 5 | Zhu–Chan G0W0 route | synthetic analytic-continuation fixtures + PySCF pbc `krgw` |

Fixtures loaded by the verifiers — `ri_cd/_common/dirac_reference/`,
`ri_cd/_common/dirac_reference_v4/`, and the paper modules (`x2camf_paper.py`,
`x2camf_eom_paper.py`) — must survive the recheck in place.
`_common/periodic_reference.py` is code that builds the periodic reference at
verification time, not a stored fixture.

The retired `redundant/` corpora and the superseded
`_common/_skipped_x2camf_ccsd_t_corpus` are not part of this tree: nothing
selects, cites, or rebuilds from them.

The same runbook applies to `corpus/resource/real_corpus/` spot-checks; there
the expected lint result is the §4 baseline (0 findings except the documented
deviations of spec §9).

## 1. Environment

One env for all steps (recreate once on a fresh host):

```sh
conda create -y -n chem-bench -c conda-forge --override-channels \
  python=3.11 pyscf pandas pyyaml
conda run -n chem-bench pip install matplotlib
PY=$(conda run -n chem-bench python -c 'import sys; print(sys.executable)')
```

Rules: **`PYTHONPATH` must be unset** for every corpus script (`env -u
PYTHONPATH`), or the read-only PySCF source checkout leaks into the import
path; thread env vars pinned to 1 for the verifiers; always run from inside
the corpus directory (the scripts resolve `_common/` and fixtures relative to
themselves):

```sh
env -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" <script>.py
```

Under Slurm, pass an explicit `--mem`: partition `pyscf` sets
`DefMemPerCPU=1024`, so a job without it is granted one gigabyte per allocated
CPU and the periodic `(T)` verifier is killed by the OOM reaper — which reads
as a verification failure but is a memory limit. 8 GiB suffices for
`pbc_rccsd_t_corpus` (about 8 minutes); every other verifier finishes in under
a minute and fits in the default.

## 2. Step 1 — numerical verification (`verify_paper_route.py`)

Per corpus, from its directory (run from the repository root):

```sh
cd corpus/resource/complex_corpus/<group>/<corpus>
env -u PYTHONPATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  "$PY" verify_paper_route.py
```

- It evaluates the paper route on a small system and writes
  `validation.json`. Success = `"passed": true` plus the corpus's maxdiff
  keys at reference-level tolerances (the existing corpus family sits at
  ~1e-12 … 1e-16; anything trending toward 1e-6 is suspect even if passed).
- **When a re-run is required vs. when a certificate stands:** re-run this
  step whenever anything touched the *equation content* — equations,
  coefficients, index roles, conjugation, the verify route itself, or
  `dimensions`. A pure schema/module upgrade that regenerates `cases.csv`
  from the same verified case list does **not** invalidate an existing
  `passed: true` (the plan's own policy: re-verify after a corpus edit or on
  a fresh host). Missing, stale, or unreadable `validation.json` means run
  it. What is *never* a substitute: the timing harness's own `verify`
  (cross-*engine* output comparison) — engines agreeing with each other
  says nothing about whether the equation is the paper's.
- **Independence bar:** the reference must not be the paper route itself.
  PySCF modules, Dirac fixture data, or a synthetic fixture built by a
  different construction each qualify; re-running the same einsums does not.
  For the two `cd_x2camf_*` corpora the dual check (synthetic **and**
  Dirac 26.1 fixture) is the point — keep both arms. Where no third-party
  package implements the route at all, an independently constructed fixture
  or a second implementation of the route in the verifier is the minimum;
  document which arm the corpus relies on.
- Scoped validation is legitimate but must be explicit: if a verifier
  honestly cannot cover a piece (XC quadrature, continuation tail), the
  `validation.json` says so, `passed` stays true, and `CORPUS.md` documents
  the scope in its numerical-verification section.
- **`dimensions` must be present and correct** — the lint uses it as the
  reference-extent source for `macs_ref` (e.g. `{"o": 4, "v": 6, "nk": 2}`).
  If a verifier doesn't record it, add it. The dimensions must agree with the
  corpus's stated orbital family at its verification extents (spec §3): a
  spinor-family corpus (`o + v = nso`) records its spinor `o`/`v` and `nso`
  where the domain is declared, never the spatial halves. The standard affine
  map `nso = 2*ao` is checked when both are recorded. Where the selected
  reference's scalar integral space differs from its spherical spinor parent,
  the reference declaration records the two spaces separately; the X2CAMF
  synthetic verification dimensions still satisfy the standard map.
- A failure means: fix the transcription (equations, coefficient, index
  roles, conjugation) and rerun. Do not adjust tolerances; do not weaken the
  reference. If the paper itself is wrong (misprint), the corpus keeps the
  paper's route only with the deviation derived and documented in
  `CORPUS.md` (real precedents: the corrected (T) root order, the corrected
  RI-HF exchange prefactors).

## 3. Step 2 — rebuild `cases.csv` (`build_corpus.py`)

Only after step 1 passes, from the same directory:

```sh
env -u PYTHONPATH "$PY" build_corpus.py
```

- The build re-derives `cases.csv` from the same case list the verifier
  checked and **asserts exact AST coverage**: every literal `np.einsum`
  string in the verified route file(s) is claimed by exactly one row (or a
  declared `also_equations` alias / declared extra). A coverage `AssertionError`
  means row list and verified route have drifted — fix the builder's case
  list (or the verifier), never the CSV by hand.
- Every corpus group shares one module in its `_common/`
  (`corpus/resource/real_corpus/{general,ri_df}/_common/`,
  `corpus/resource/complex_corpus/{general,ri_cd}/_common/`). As part of this
  recheck, upgrade each complex module to the canonical (packed-aware,
  `source_detail`/`macs_exact`/`macs_ref`-emitting) variant — port of
  `corpus/resource/real_corpus/general/_common/binary_case.py` — keeping the
  complex extents tuples (e.g. `('ao','o','v','naux')` where used; the `g`
  domain is forbidden, spec §3) and passing the verification `dimensions` in
  as reference extents. Then rerun **all** in-scope builds so the whole corpus
  family lands on one schema at once (ten corpora after the 2026-11-15
  `pbc_r_ri_mp2_corpus` retirement to `redundant/`; the pass itself rebuilt
  all eleven then in scope). Where a `CORPUS.md` is generated (the `somf`
  pattern), regenerate; hand-maintained prose sections stay hand-maintained.
- Recommended hardening while touching builders (the real corpus already
  does this in five corpora): have `build_corpus.py` refuse to run unless
  `validation.json` exists and says `passed: true`.

## 4. Step 3 — schema lint (default + strict header)

Save the script from §7 (it needs only NumPy, no PySCF) as
`corpus/lint_corpus.py`, then run per corpus:

```sh
python3 corpus/lint_corpus.py corpus/resource/complex_corpus/<group>/<corpus>            # invariants
python3 corpus/lint_corpus.py corpus/resource/complex_corpus/<group>/<corpus> --check-header  # + canonical schema
```

It checks, row by row: two-operand executable equation; index/shape/domain
columns consistent with `equation`; `summed_indices` correct;
`index_domains` = the A,B,C first-appearance letter list; no `g` extent
domain or `g_exponent` column (spec §3); `degree` and
`*_exponent` = base-domain counting (packed pairs count squared, affine
domains count as their base power — `nso` → `ao^1`, never an `nso_exponent`
column — components excluded); `macs` monomial in canonical order (affine
names kept); standard affine `nso = 2*ao` consistency when `validation.json`
records both (a separately declared Cartesian/spherical reference split is not
an affine row-domain map); `packed` ⇔ `pair_extents` and
`packed` → `packed_equation`/`macs_exact`; `np.einsum(equation, A, B)`
actually runs at small extents and produces `C_shape`; `macs_ref` matches
the product at the `validation.json` dimensions; `sequence` is 1..N and
reproducible from the canonical sort key; `case_id` unique and slash-free;
coefficient vocabulary.

**Baseline before the 2026-11-15 pass** (default mode) — the expected starting
state of the recheck was:

| Corpus | Findings |
|---|---|
| all complex corpora then in scope (11; `pbc_r_ri_mp2_corpus` retired to `redundant/` after the pass) | 1 each: header missing the 7 canonical columns (`source_detail`, `domain`, `packed`, `packed_equation`, `pair_extents`, `macs_exact`, `macs_ref`) — closed by the §3 module upgrade |
| `somf_cpscf_corpus` | +5: symbolic coefficients (`+a_x`, `alpha^2*gprime/4`, `-alpha*gprime/(4*S)`, 2× `+3*alpha^2*gprime/8`) |
| `pbc_r_ri_bse_corpus` | +1: `alpha^(S/T)` coefficient |
| `rccsd_corpus` (real, reference) | 0 — also 0 with `--check-header` |

**State after the 2026-11-15 pass:** the `_common/binary_case.py` upgrade
(canonical rccsd-grade module + the `nso` affine map + `reference_dims`),
the somf/bse coefficient normalizations (spec §7: signed-rational skeleton
in `coefficient`, folded physics constants and selectors in `transform`),
and the completed `dimensions` (bse/gw gained `ao`; ao2mo carries the
delegated certificate's dims; x2c and ghf_gks already record theirs) leave
**every in-scope complex corpus at 0 findings in default mode and with
`--check-header`** (ten corpora after the same-day retirement of
`pbc_r_ri_mp2_corpus` to `redundant/`, which itself passed 0/0 at the pass)
— on par with the real `rccsd_corpus` reference. No
waivers are in force. One harness-readiness caveat stands (§6):
`cd_x2camf_ccsd_corpus` row `fae.cd_outer_v` is written `fP,Pae->ae`, so
its label `f` occurs in one operand only; the executability pass does not
catch it, the selection rule never selects that row, and it goes back to
the transcription. The earlier caveat is closed —
[`selection_rules.md`](selection_rules.md) selects by cost, not by rung,
so a corpus with a single `macs` rung needs no clause of its own.

## 5. Step 4 — cross-file consistency (checklist)

Per corpus, confirm by reading (these are not lintable):

- [ ] `CORPUS.md` names the paper(s) and links their canonical DOI/arXiv
      sources, which are also indexed in `paper_sources.json`. Optional local
      reference copies listed as `local_pdf_paths` are gitignored and are
      never required by verification.
- [ ] `CORPUS.md` documents: the index-domain vocabulary (momentum-as-
      metadata and `component`; the `g` domain is forbidden — spec §3), the
      `stage` vocabulary, the
      extents tuple and sort-key tie-breaks, any packed-domain declarations,
      any kept deviations, and a numerical-verification section whose
      maxdiffs match the current `validation.json`.
- [ ] `CORPUS.md` states the corpus's extent relation / orbital family
      (spec §3): spatial `ao = o + v` or spinor `o + v = nso`, with `nso`
      declared and used for spinor-AO letters where rows mix bases. The usual
      affine `nso = 2*ao` is stated only when the same spherical parent basis
      applies; any separate Cartesian scalar integral space and native packed
      spinor-AO storage are named distinctly. The `validation.json`
      dimensions agree with the declared verification system (spinor corpora
      record spinor counts).
- [ ] `CORPUS.md`'s corpus table matches `cases.csv` row-for-row (same
      cases, same equations, same coefficients). If the table is generated
      by the builder, this is automatic — prefer that.
- [ ] `validation.json`: `passed: true`; `dimensions` present and equal to
      the extents `macs_ref` was computed at; scoped-validation statements
      (if any) mirrored in `CORPUS.md`.
- [ ] Every `source` key in the CSV resolves to a paper/equation the
      `CORPUS.md` declares (no invented tags — the real corpus's
      `TableII-a` lesson).
- [ ] Cross-corpus term naming: recurring physical quantities use the
      vocabulary tokens of spec §2.1 (`coulomb`/`exchange`, `sigma*`,
      `t1`/`t2`, `gamma*`, `df`/`ao`); same quantity ⇒ same token in every
      corpus, and grandfathered real-corpus ids (`J.*` ≡ `coulomb`,
      `K.*` ≡ `exchange`) are recorded as aliases in the `CORPUS.md` of
      both sides of the pairing.
- [ ] Packed rows, if any: each is einsum-expressible per spec §6.2 (the
      lint's executability check covers the mechanics; the *legality* —
      paper-stored packing, weights outside the contraction, no triangle
      extraction — is a reading judgment, documented in the row's
      `transform`/`source_detail` and the `CORPUS.md` derivation section).
- [ ] No corpus reads a sibling corpus's `cases.csv`; shared material lives
      in `_common/` (fixture-level delegation like `cd_ri_ao2mo`'s
      `checked_by` is fine and its `validation.json` must say so).

## 6. Step 5 — harness-readiness, then sign off

- [ ] Selection is reproducible from the CSV alone: from the repository
      root, `python3 corpus/selection/build_selection.py --check` reports
      `selection.csv` up to date once this corpus's rows are in
      `corpus_index.csv` (the builder reads each row's equation and index
      domains at the reference extents of
      [`selection_rules.md`](selection_rules.md); after the rows change, run
      it without `--check` to rebuild the table). Every row the corpus has
      selected names its entry reason.
- [ ] Every row is transcribable: two operands, single-char labels, every
      domain resolvable to an extent formula (the lint's executability pass
      is exactly this).
- [ ] Footprint sanity for every row: in `corpus/selection/selection.csv`
      the row's `footprint` and `peak` (A+B+C and A+B+2C at the reference
      extents of [`selection_rules.md`](selection_rules.md)) follow from its
      equation and index domains, and its tier follows §3.7 there: the 48 GiB
      line for f64, and both that line and the 1e11 per-call-MAC line for c64.
      A tier-2 row is reported with its peak and per-call MACs, not failed.

**Sign-off** = one summary row per corpus:

```
corpus | rows | validation passed | lint (default/strict) | waivers
```

plus, for anything waived (a kept symbolic coefficient, a scoped
verification), one sentence each with the `CORPUS.md` section that carries
the justification. `validation.json` stays the per-corpus certificate; no
tensor data, energies, or timings are stored anywhere in a corpus directory.

## 7. The lint script

```python
#!/usr/bin/env python3
"""Lint one corpus's cases.csv against the canonical schema.

Usage:
    python3 lint_corpus.py <corpus_dir> [--check-header]

Checks (each failure prints one line, exit 1 if any):
  1. --check-header: header is exactly the canonical column list
     (corpus-specific extent columns allowed in the declared order).
  2. Structural invariants, row by row:
       - equation splits into exactly two operands and an output
       - A/B/C index, domain and shape columns agree with equation
       - summed_indices = labels in both operands and not in the output
       - index_domains lists every letter once, A,B,C first-appearance order
       - no `g` extent: no g_exponent column and no `g` domain (spec §3 —
         momentum is call metadata, general MOs ride `ao`)
       - degree and *_exponent count base-domain powers (a packed pair
         letter contributes its base domain squared; an affine-domain letter
         contributes its base domain to the declared power, e.g. nso -> ao)
       - macs monomial matches the canonical domain order (packed/affine
         names kept, never an nso_exponent column)
       - packed <=> pair_extents; packed -> packed_equation non-empty
       - case_id unique, no '/', coefficient vocabulary
  3. Executability: np.einsum(equation, A, B) at small extents produces
     the declared C shape (packed pair domains evaluated by formula).
  4. sequence column is 1..N and reproducible from the canonical sort key.
  5. macs_ref integer consistency when reference extents resolve.

Rows using a corpus-declared packed domain outside the standard map
(e.g. s3root) are skipped in checks 2/3/5 with a notice.
"""
import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

CORE = ['sequence', 'case_id', 'stage', 'source', 'source_detail', 'paper_term',
        'equation', 'A_indices', 'A_domains', 'A_shape', 'B_indices',
        'B_domains', 'B_shape', 'C_indices', 'C_domains', 'C_shape',
        'summed_indices', 'summed_domains', 'index_domains', 'coefficient',
        'transform', 'domain', 'packed', 'packed_equation', 'pair_extents',
        'also_equations', 'macs', 'macs_exact', 'macs_ref', 'degree']

# Packed pair domains -> (base domain, base exponent, extent formula).
PACKED = {
    'oroot': ('o', 2, 'o*(o-1)//2'),
    'osym': ('o', 2, 'o*(o+1)//2'),
    'vroot': ('v', 2, 'v*(v-1)//2'),
    'vsym': ('v', 2, 'v*(v+1)//2'),
    'ao_root': ('ao', 2, 'ao*(ao-1)//2'),
}

# Affine domains -> (base domain, base exponent, extent formula): named
# multiples of a base extent (spec §3). Not extent-block columns; a letter
# counts as its base domain to the base power; macs keeps the affine name.
AFFINE = {
    'nso': ('ao', 1, '2*ao'),
}

SMALL = {'o': 4, 'v': 6, 'ao': 10, 'naux': 12, 'nk': 3, 'component': 3}

COEF = re.compile(r'^[+-]\d+(/\d+)?$')                 # +1, -1/2, +2, ...
COEF_CHARS = set('0123456789.+-*/() piNk^')


def coefficient_evaluates(s):
    """True for signed rationals and Nk-normalization monomials.

    Accepts +1, -1/2, +1/Nk^3, -1/(pi*Nk): strings over digits, pi and Nk
    that evaluate to a number with Nk=1. Rejects physics symbols (a_x,
    alpha, gprime, S/T selectors): those are not fixed scalars of the
    binary and must be resolved by hand.
    """
    if not set(s) <= COEF_CHARS:
        return False
    try:
        expr = re.sub(r'(\d)\s*Nk', r'\1*Nk', s.replace('^', '**'))
        val = eval(expr, {'__builtins__': {}},  # noqa: S307
                   {'Nk': 1, 'pi': 3.141592653589793})
        return val != 0
    except Exception:  # noqa: BLE001
        return False


def small_extent(domain, known=None):
    if domain in (known or {}):
        return known[domain]
    if domain in SMALL:
        return SMALL[domain]
    if domain in PACKED:
        base, _, formula = PACKED[domain]
        n = (known or {}).get(base, SMALL.get(base))
        return eval(formula, {}, {base: n}) if n is not None else None
    if domain in AFFINE:
        base, _, formula = AFFINE[domain]
        n = (known or {}).get(domain) or (known or {}).get(base, SMALL.get(base))
        return eval(formula, {}, {base: n}) if n is not None else None
    return None


def monomial(ordered_domains, counts):
    parts = []
    for d in ordered_domains:
        n = counts[d]
        parts.append(d if n == 1 else f'{d}^{n}')
    return '*'.join(parts) or '1'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('corpus_dir')
    ap.add_argument('--check-header', action='store_true')
    args = ap.parse_args()
    base = Path(args.corpus_dir)
    f = base / 'cases.csv'
    with f.open() as handle:
        header = next(csv.reader(handle))
    rows = list(csv.DictReader(f.open()))
    problems = []

    def bad(row, msg):
        problems.append(f"[{row['case_id']}] {msg}")

    # --- 1. canonical header -------------------------------------------------
    extent_cols = [c for c in header if c.endswith('_exponent')]
    extents = [c[:-len('_exponent')] for c in extent_cols]
    missing = [c for c in CORE if c not in header]
    if missing:
        problems.append(f'header missing canonical columns: {missing}')
    extra = [c for c in header
             if c not in CORE and not c.endswith('_exponent')]
    if extra:
        problems.append(f'header has non-canonical columns: {extra}')
    if 'g' in extents:
        problems.append("g_exponent column forbidden (spec §3: 'g' is not a "
                        "legal extent domain; use explicit 'nk' for momentum "
                        "axes under Rule 2A, and 'ao' for general MOs)")
    if args.check_header:
        if header != CORE + extent_cols or not extent_cols:
            problems.append(f'header is not the canonical schema: {header}')
        elif [c for c in header if c in CORE] != CORE:
            problems.append('canonical columns out of order')

    # Reference extents from validation.json dimensions, if present.
    known = None
    vj = base / 'validation.json'
    if vj.exists():
        dims = json.loads(vj.read_text()).get('dimensions', {})
        alias = {'nocc': 'o', 'nao': 'ao'}
        known = {alias.get(k, k): v for k, v in dims.items()}
        if 'nso' in known and 'ao' in known \
                and known['nso'] != 2 * known['ao']:
            problems.append(
                f'dimensions inconsistent with the affine map: '
                f"nso={known['nso']} != 2*ao ({2 * known['ao']}); "
                'spinor corpora record spinor counts (spec §3)')

    seen_ids = set()
    for r in rows:
        cid = r['case_id']
        g = lambda col: (r.get(col) or '').strip()  # noqa: E731
        if '/' in cid:
            bad(r, "case_id contains '/' (breaks harness family ids)")
        if cid in seen_ids:
            bad(r, 'duplicate case_id')
        seen_ids.add(cid)

        # --- 2. structure ----------------------------------------------------
        eq = r['equation']
        if '->' not in eq:
            bad(r, f'no -> in equation {eq!r}')
            continue
        left, out = eq.split('->')
        ops = left.split(',')
        if len(ops) != 2 or not all(ops):
            bad(r, f'not a two-operand einsum: {eq!r}')
            continue
        a, b = ops
        idom = dict(x.split(':') for x in r['index_domains'].split(',')
                    if ':' in x)
        letters = list(dict.fromkeys(a + b + out))
        if list(idom) != letters:
            bad(r, 'index_domains is not the A,B,C first-appearance letter list')
        unknown = set(letters) - set(idom)
        if unknown:
            bad(r, f'letters missing from index_domains: {sorted(unknown)}')
            continue
        if 'g' in idom.values():
            bad(r, 'g domain forbidden (spec §3); momentum is call metadata '
                   "and general MOs ride 'ao'")
            continue

        undeclared = {d for d in idom.values()
                      if d not in SMALL and d not in PACKED
                      and d not in AFFINE and d != 'component'
                      and d not in extents}
        if undeclared:
            bad(r, f'corpus-declared packed domains {sorted(undeclared)}: '
                   f'exponents/macs are hand-declared; check them against '
                   f'CORPUS.md (recomputation skipped)')
            continue

        for pre, op in (('A', a), ('B', b), ('C', out)):
            if r.get(pre + '_indices', '') != op:
                bad(r, f'{pre}_indices {r.get(pre + "_indices")!r} != '
                       f'equation {op!r}')
            want = ','.join(idom[c] for c in op) or 'scalar'
            if r.get(pre + '_shape', '') != want:
                bad(r, f'{pre}_shape {r.get(pre + "_shape")!r} != {want!r}')
            want_d = ','.join(f'{c}:{idom[c]}' for c in op) or 'scalar'
            if r.get(pre + '_domains', '') != want_d:
                bad(r, f'{pre}_domains {r.get(pre + "_domains")!r} != '
                       f'{want_d!r}')

        exp_summed = ''.join(c for c in dict.fromkeys(a + b)
                             if c in a and c in b and c not in out)
        if r.get('summed_indices', '') != exp_summed:
            bad(r, f'summed_indices {r.get("summed_indices")!r} != '
                   f'{exp_summed!r}')
        want_sd = ','.join(f'{c}:{idom[c]}' for c in exp_summed)
        if r.get('summed_domains', '') != want_sd:
            bad(r, f'summed_domains {r.get("summed_domains")!r} != '
                   f'{want_sd!r}')

        # degree / exponents / macs (base-domain powers; component excluded;
        # packed counts toward its base domain, never itself)
        counts = Counter()
        exponents = {e: 0 for e in extents}
        appearance = []
        for c in letters:
            d = idom[c]
            if d == 'component':
                continue
            counts[d] += 1
            if d not in appearance:
                appearance.append(d)
            if d in PACKED:
                bdom, bexp = PACKED[d][:2]
                exponents[bdom] = exponents.get(bdom, 0) + bexp
            elif d in AFFINE:
                bdom, bexp = AFFINE[d][:2]
                exponents[bdom] = exponents.get(bdom, 0) + bexp
            else:
                exponents[d] = exponents.get(d, 0) + 1
        deg = sum(exponents.values())
        if str(deg) != r.get('degree', ''):
            bad(r, f'degree {r.get("degree")!r} != {deg}')
        for e in extents:
            if str(exponents.get(e, 0)) != r.get(f'{e}_exponent', ''):
                bad(r, f'{e}_exponent {r.get(e + "_exponent")!r} != '
                       f'{exponents.get(e, 0)}')
        ordered = [d for d in extents if counts.get(d)] + [
            d for d in appearance if d not in extents]
        want_macs = monomial(ordered, counts)
        if r.get('macs', '') != want_macs:
            bad(r, f'macs {r.get("macs")!r} != {want_macs!r}')

        # packing metadata: packed <=> pair_extents; packed -> readable form
        is_packed = bool(g('packed'))
        pair = g('pair_extents')
        if is_packed != (pair not in ('', '—')):
            bad(r, 'packed and pair_extents must be filled together '
                   '(em dash counts as empty)')
        if is_packed and not g('packed_equation'):
            bad(r, 'packed row without packed_equation')

        # coefficient vocabulary: signed rational or Nk normalization
        if not (COEF.match(r['coefficient'])
                or coefficient_evaluates(r['coefficient'])):
            bad(r, f'coefficient {r["coefficient"]!r} outside signed-rational/'
                   f'Nk vocabulary (normalize or justify in CORPUS.md)')

        # aliases parse
        for alias in (g('also_equations')).split('|'):
            if alias and '->' not in alias:
                bad(r, f'also_equations entry {alias!r} has no ->')

        if is_packed and not g('macs_exact'):
            bad(r, 'packed row without macs_exact')

        # --- 3. executability -------------------------------------------------
        shapes = {}
        ok = True
        for c in letters:
            e = small_extent(idom[c], known)
            if e is None:
                bad(r, f'domain {idom[c]!r} not evaluable at small extents')
                ok = False
            shapes[c] = e
        if ok:
            try:
                A = (np.random.rand(*[shapes[c] for c in a])
                     + 1j * np.random.rand(*[shapes[c] for c in a]))
                B = (np.random.rand(*[shapes[c] for c in b])
                     + 1j * np.random.rand(*[shapes[c] for c in b]))
                C = np.einsum(eq, A, B)
                got = ('scalar' if C.ndim == 0
                       else ','.join(idom[c] for c in out))
                if got != r.get('C_shape', ''):
                    bad(r, f'einsum output {got!r} != C_shape '
                           f'{r.get("C_shape")!r}')
            except Exception as exc:  # noqa: BLE001
                bad(r, f'einsum not executable: {exc}')

        # --- 5. macs_ref ------------------------------------------------------
        if g('macs_ref'):
            n = 1
            for c in letters:
                e = small_extent(idom[c], known)
                if e is None:
                    n = None
                    break
                n *= e
            if n is not None and str(n) != r['macs_ref']:
                bad(r, f'macs_ref {r["macs_ref"]} != {n} at reference '
                       f'extents {known}')

    # --- 4. sequence ordering -------------------------------------------------
    seqs = [int(r['sequence']) for r in rows]
    if seqs != list(range(1, len(rows) + 1)):
        problems.append('sequence is not 1..N in file order')
    else:
        def key(r):
            ext = {e: int(r.get(f'{e}_exponent') or 0) for e in extents}
            return (-int(r['degree']), ext.get('o', 0),
                    -ext.get('naux', 0), -ext.get('ao', 0), r['case_id'])
        if [r['case_id'] for r in rows] != [r['case_id'] for r in
                                            sorted(rows, key=key)]:
            problems.append('file order != canonical sort key '
                            '(degree desc, o asc, naux desc, ao desc, case_id)')

    for p in problems:
        print(p)
    print(f'{f}: {len(rows)} rows, {len(problems)} problems')
    sys.exit(1 if problems else 0)


if __name__ == '__main__':
    main()
```

## 8. Failure modes → responses

| Symptom | Meaning | Response |
|---|---|---|
| lint: `header missing canonical columns` | corpus still on a pre-packing shared module | do the §3 `_common` module upgrade + rebuild all |
| lint: `coefficient … outside vocabulary` | symbol not evaluable from extents | normalize into `transform`, or justify in `CORPUS.md` + waive at sign-off |
| lint: `einsum not executable` / output ≠ `C_shape` | equation not a literal einsum (often an illegal pack — spec §6.2) | re-express the row (dense, or operand-side folding), rebuild |
| lint: `packed and pair_extents must be filled together` | partial packing metadata | complete the row's packing columns |
| lint: `macs_ref … != n` | reference extents drifted from `validation.json` | fix `dimensions` or the builder's reference wiring |
| lint: `file order != canonical sort key` | hand-ordered or stale sequence | rebuild; never reorder rows by hand |
| lint: `corpus-declared packed domains …` | one-off compound root (s3root-style) | verify its hand-declared exponents against the extent formula; document in `CORPUS.md` |
| build: coverage `AssertionError` | rows and verified route diverged | fix the builder's case list / aliases; never hand-edit the CSV |
| verify: maxdiff too large | transcription bug (wrong index roles, coefficient, conjugation, missing permutation) | fix the equations; rerun verify; do not loosen tolerances |
| verify: passes only against itself | independence bar broken | restore an independent reference arm (PySCF/Dirac/synthetic) |
| imports explode / wrong PySCF | `PYTHONPATH` leak or wrong env | `env -u PYTHONPATH`, `chem-bench` env only |
| `KeyError` on `_common` fixtures | moved corpus dirs apart | restore layout; corpora resolve `_common` relative to themselves |
