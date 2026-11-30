# mp-reverse-pourbaix-paper

Scripts that pre-compute the Pourbaix decomposition energies (G_pbx) behind the Reverse Pourbaix
Explorer on the Materials Project
([next-gen.materialsproject.org/reverse-pourbaix](https://next-gen.materialsproject.org/reverse-pourbaix)).
They accompany the paper "The Reverse Pourbaix Explorer: a condition-first screening tool of aqueous
stability on the Materials Project" (Digital Discovery, manuscript in revision; preprint on ChemRxiv,
[doi:10.26434/chemrxiv.15011970/v1](https://doi.org/10.26434/chemrxiv.15011970/v1)). The repository
also contains the scripts that derive adsorption energies from Open Catalyst 2022 (OC22), and a
minimal script that reproduces the interactive heatmap. It does not contain the full web application.

## Files

| Path | Purpose |
|---|---|
| `schema.py` | The (pH, V) grid and the Parquet schema |
| `pourbaix_cache.py` | SQLite entry cache, a `PourbaixDiagram` subclass, vectorised decomposition-energy scan over the grid |
| `downloader.py` | Queries the MP API, computes G_pbx for every material at every grid point, writes the Parquet files the web app reads |
| `app.py` | Minimal Dash app that shows the interactive reverse Pourbaix heatmap from `reverse_pourbaix_heatmap.parquet` |
| `oc22_paper_scripts/` | Derives adsorption energies from OC22 total energies (see its own README) |
| `requirements.txt` | Python dependencies for `schema.py`, `pourbaix_cache.py` and `downloader.py` (not `app.py`) |

## Running the pre-computation

```bash
pip install -r requirements.txt
export MP_API_KEY=<your Materials Project API key>
python downloader.py          # run from the repository root
```

`downloader.py` writes a cache directory `pbx_cache/` and three Parquet files in the working
directory (see below). The worker count is set by `num_procs` in the `__main__` block (default 12).
The published data took about half a day on 24 CPU cores.

The script queries whichever Materials Project database release is live when it runs. The published
data used release v2025.09.25, so a new run against a later release will give different results.

Notes on the cache, from the module docstring of `downloader.py`:

```
Restart a timed-out / crashed run (same MP data):
    rm -rf pbx_cache/parquet_dataset/        # avoid duplicate rows
    # KEEP sqlite + summary_docs -> cached chemsystems skip the network and
    # the restart resumes fast.
    # (optionally bump num_procs / slurm --cpus-per-task / --mem first)

New materials added to MP (new DB release) — update the parquet:
    rm -f  pbx_cache/summary_docs.jsonl.gz   # REQUIRED: re-fetch the catalog,
                                             # else new materials are invisible
    rm -rf pbx_cache/parquet_dataset/        # avoid duplicate rows
    # sqlite can be KEPT (auto-invalidated by the new db version) or deleted
    # to reclaim space — either way the new run re-fetches every chemsys.

Fully clean run from scratch:
    rm -rf pbx_cache/                        # drop all caches

Always wipe parquet_dataset/ before any run; delete
summary_docs.jsonl.gz whenever the MP catalog may have changed; keep the
sqlite cache to make same-version restarts effectively free.
```

## Settings and output

- Energies: Materials Project GGA and GGA+U (PBE) entries with the MaterialsProject2020Compatibility
  scheme.
- Pourbaix settings: `filter_solids = True`, ion concentration 10⁻⁶ M, otherwise pymatgen defaults.
- Grid: pH 0 to 14 in steps of 1; potential −2 to +2 V vs SHE in steps of 0.5 V; 15 × 9 = 135
  conditions.
- Materials covered in the published data: 151,435.

G_pbx is the column `decomposition_energy`, in eV/atom. A material is *retained* at a cutoff when
G_pbx is at or below that cutoff, and *on the Pourbaix hull* when G_pbx = 0.

`reverse_pourbaix.parquet`: one row per material per grid point.

| Column | Type | Content |
|---|---|---|
| `mp_id` | string | Materials Project ID |
| `filter_solids` | bool | Always `True` |
| `ion_concentration` | float64 | Always 1e-6 (M) |
| `pH` | int8 | 0 to 14 |
| `V` | float32 | −2.0 to 2.0, V vs SHE |
| `decomposition_energy` | float32 | G_pbx, eV/atom |

`reverse_pourbaix_enriched.parquet`: the same rows without `filter_solids` and `ion_concentration`,
with these columns added from the Materials Project summary endpoint:

| Column | Type | Unit |
|---|---|---|
| `formula_pretty` | category | |
| `band_gap` | float32 | eV |
| `energy_above_hull` | float32 | eV/atom |
| `formation_energy_per_atom` | float32 | eV/atom |

`reverse_pourbaix_heatmap.parquet`: one row per grid point and cutoff, with columns `pH`, `V`,
`cutoff` (eV/atom) and `count`. Here `count` is the number of materials with `decomposition_energy`
≤ `cutoff` at that (pH, V). The cutoffs are 0.1, 0.2, 0.3, 0.4 and 0.5 eV/atom, the same options the
live application offers; its default is 0.2 eV/atom.

## Viewing the heatmap

`app.py` reproduces the reverse Pourbaix heatmap from `reverse_pourbaix_heatmap.parquet` (from the
Zenodo record, see [Data](#data)) using the `ReversePourbaixDiagramComponent` of
[Crystal Toolkit](https://github.com/materialsproject/crystaltoolkit) and Dash. It does not need an
API key or the pre-computation above.

```bash
# install Crystal Toolkit and its requirements, see github.com/materialsproject/crystaltoolkit
python app.py path/to/reverse_pourbaix_heatmap.parquet
```

Then open http://127.0.0.1:8050. Without an argument, the script looks for
`reverse_pourbaix_heatmap.parquet` in the working directory. Its requirements are those of Crystal
Toolkit and are not in `requirements.txt`; use a Crystal Toolkit version that includes
`ReversePourbaixDiagramComponent`.

## OC22 adsorption energies

`oc22_paper_scripts/` reproduces the 27,682 adsorbate–slab adsorption energies published as the
MPContribs project
[`open_catalyst_2022`](https://next-gen.materialsproject.org/contribs/projects/open_catalyst_2022)
from the public OC22 release. See [`oc22_paper_scripts/README.md`](oc22_paper_scripts/README.md) for
usage and verification.

## Data

The data is not in this repository. It is in the Zenodo record
[doi:10.5281/zenodo.24678855](https://doi.org/10.5281/zenodo.24678855), which holds:

1. The two pre-computed G_pbx datasets, `reverse_pourbaix_enriched.parquet` and
   `reverse_pourbaix_heatmap.parquet`.
2. The adsorption energies and structures behind Supplementary Figure 3 (\*C versus \*CO on pure
   metals and model alloys). This data is on Zenodo only; there is no script for it in this
   repository.
3. A copy of the scripts in this repository.

The OC22-derived adsorption energies are not on Zenodo as a file; they are the MPContribs project
linked above.

## Software versions

The published data was computed with Python 3.11.3, pymatgen 2026.3.23, mp-api 0.46.1 and
emmet-core 0.86.4. These are pinned in `requirements.txt`. The versions of numpy, pyarrow, pandas,
pydantic and monty were not recorded, so they are listed without pins. `oc22_paper_scripts/` has its
own `requirements.txt` with different versions.

## How to cite

Until the journal version is published, please cite the preprint:

L. Karlsson, M.-H. Chiu, T. S. Mathis, B. Foley, M. S. Nissen, P. Beck, P. Huck, K. A. Persson and
A. Bagger, "The Reverse Pourbaix Explorer: a condition-first screening tool of aqueous stability on
the Materials Project", ChemRxiv, doi:10.26434/chemrxiv.15011970/v1.

For the data, cite the Zenodo record: doi:10.5281/zenodo.24678855.

Corresponding author: Alexander Bagger, alexbag@dtu.dk.

## Licence

The code in this repository is released under the MIT licence (see `LICENSE`). The data in the Zenodo
record is released under CC BY 4.0.
