# 3D_Fig

Data and build tooling for the tcontract-rs corpus method atlas — the
three-dimensional map of the selected benchmark methods (relativity ×
periodicity × ERI factorization).

Everything the atlas needs lives in this folder. The one file mirrored from
elsewhere is the corpus index, kept identical to the repository's copy:

| Path | Contents |
|---|---|
| `data/corpus-index.csv` | source table; identical to [`../corpus/corpus_index.csv`](../corpus/corpus_index.csv) |
| `data/methods.js` | generated viewer payload (`window.CORPUS_DATA`) |
| `assets/method-atlas.svg` | generated vector preview, rendered by the site README |
| `scripts/build_data.py` | CSV to `methods.js` |
| `scripts/build_previews.py` | self-contained `method-atlas.html` plus the SVG preview |

Both scripts use only the Python standard library.

## Rebuilding

```sh
python3 scripts/build_data.py
python3 scripts/build_previews.py
```

The viewer shell (`index.html`, `app.js`, `styles.css`) sits beside `data/`
and `assets/`, so this folder is self-contained:

- `build_previews.py` reads `index.html`, `styles.css` and `app.js` here and
  writes `method-atlas.html` back here, plus `assets/method-atlas.svg`;
- `build_data.py` reads `data/corpus-index.csv` and writes `data/methods.js`.

```
tcontract-qcbench/
├── README.md
├── corpus/
└── 3D_Fig/
    ├── index.html  app.js  styles.css  method-atlas.html
    ├── data/  scripts/  assets/
```

Neither script touches the network or writes outside `3D_Fig/`.
