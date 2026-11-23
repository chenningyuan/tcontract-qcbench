# Tensor4All Corpus Method Atlas

A three-dimensional map of the selected benchmark methods, using three coordinates:

- **X — Relativity:** non-relativistic / relativistic
- **Y — Periodicity:** molecular / periodic (PBC)
- **Z — ERIs:** non-factored (direct) / factored (RI/DF, GDF, CD)

## Encoding

- **Blue:** real orbitals (`f64`); **orange:** complex orbitals (`c64`). Periodicity is shown only by the Y axis.
- **`r-`:** spin-restricted method; **`k-`:** periodic k-point method.
- **`RI/DF-`, `GDF-`, `CD-`:** explicit ERI factorization route. Direct routes have no factorization prefix.
- White background with thicker axes; circles represent factored ERIs and diamonds represent non-factored ERIs.

## Interactive 3D viewer

**[Open the single-file interactive 3D viewer](method-atlas.html)**

On the linked GitHub file page, select **Download raw file**, then double-click the downloaded `method-atlas.html`. It works locally in a modern browser with **no server, installation, or network access**.

- **Drag:** rotate the 3D scene
- **Mouse wheel:** zoom
- **Shift + drag:** pan
- **Click a point:** inspect the method, corpus, cases, route, Hamiltonian, representation, and sources
- **Keyboard:** arrow keys, `+` / `−`, and `Home` to reset

The viewer contains all CSS, JavaScript, and corpus data in one HTML file. GitHub README pages sanitize JavaScript, and this private repository's current GitHub plan does not provide Pages, so the interactive viewer cannot execute directly inside this README.

## Vector preview

The image below is an SVG, not a raster screenshot; it remains sharp at any zoom level. Use the HTML file above for mouse interaction.

[![Three-dimensional atlas of the selected Tensor4All benchmark methods](assets/method-atlas.svg)](method-atlas.html)

**20 method corpora · 340 benchmark cases · 6 occupied regions**

## Data and scope

The source is [`data/corpus-index.csv`](data/corpus-index.csv), copied from `../out/corpus_index.csv`. Each point represents one method corpus; bubble area is proportional to its number of cases. Points are slightly distributed within each octant to prevent overlap. The viewer also provides a complete method table as a text alternative.

The shared `cd_ri_ao2mo_corpus` setup row (6 cases) is retained in the CSV but excluded from the binary method map because its relativity and periodicity are marked `shared`. The two unoccupied regions are relativistic + periodic, with factored and non-factored ERIs.

After editing the CSV, regenerate the viewer data, standalone HTML, and SVG preview with:

```sh
python3 scripts/build_data.py
python3 scripts/build_previews.py
```

Both scripts use only the Python standard library.
