# Tensor4All Corpus Method Atlas

A three-dimensional map of the selected benchmark methods, using the three requested coordinates:

- **X — Relativity:** non-relativistic / relativistic
- **Y — Periodicity:** molecular / periodic (PBC)
- **Z — ERIs:** non-factored (direct) / factored (RI/DF, GDF, CD)

[![Three-dimensional atlas of the selected Tensor4All benchmark methods](assets/method-atlas.png)](index.html)

**20 method corpora · 340 benchmark cases · 6 occupied regions**

## Interactive viewer

Open **`index.html`** in a browser to **drag and rotate**, **scroll to zoom**, **Shift + drag to pan**, and select individual methods. The viewer also supports arrow keys, `+` / `−`, pinch gestures, and a reset button. Click a point or use the method table to inspect its corpus, case count, route, Hamiltonian, representation, and sources.

For GitHub viewers, publish this branch with **Settings → Pages → Deploy from a branch → `main` / (root)**. The README image is static because GitHub sanitizes interactive content in Markdown; the published `index.html` provides the interactive version. GitHub Pages availability and private-repo access controls depend on the repository owner's GitHub plan.

To run locally from the repository root:

```sh
python3 -m http.server 8000
```

Then visit `http://localhost:8000`. Opening `index.html` directly also works; the viewer has no external JavaScript or data-service dependencies.

## Data and scope

The source is [`data/corpus-index.csv`](data/corpus-index.csv), copied from `../out/corpus_index.csv`. Each point represents one method corpus; bubble area is proportional to its number of cases. Points are slightly distributed within each octant to prevent overlap.

The shared `cd_ri_ao2mo_corpus` setup row (6 cases) is retained in the CSV but excluded from the binary method map because its relativity and periodicity are marked `shared`. The two unoccupied regions are relativistic + periodic, with factored and non-factored ERIs.

After editing the CSV, regenerate the viewer data with:

```sh
python3 scripts/build_data.py
```

The script uses only the Python standard library. It validates the axis categories and reports the number of methods, cases, and occupied regions.
