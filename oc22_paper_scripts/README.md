# OC22 adsorption-energy dataset on MPContribs — reproduction scripts

Scripts that produce the dataset published on MPContribs as project
[`open_catalyst_2022`](https://contribs.materialsproject.org/projects/open_catalyst_2022)
(27,682 adsorbate+slab systems) from the public Open Catalyst 2022 (OC22) release
(Tran et al., *ACS Catal.* 2023, [doi:10.1021/acscatal.2c05426](https://doi.org/10.1021/acscatal.2c05426)).

| file | purpose |
|---|---|
| `download_data.sh` | download the OC22 source data and verify it against `SHA256SUMS` |
| `build_dataset.py` | filtering, clean-slab join, adsorption energies, de-duplication → final table + structures |
| `upload_mpcontribs.py` | (optional) build the trajectory attachments and submit to MPContribs |
| `requirements.txt` | Python dependencies (verified versions) |

## Usage

```bash
pip install -r requirements.txt
export OC22_DATA_ROOT=/path/with/40GB/free
./download_data.sh                    # SKIP_TRAJ=1 skips the 36 GB trajectories
python build_dataset.py               # -> $OC22_DATA_ROOT/oc22_dataset/
python upload_mpcontribs.py --dry-run --limit 3   # optional; needs the trajectories
```

`build_dataset.py` needs only the metadata and LMDBs (~125 MB); it takes ~12 min on one CPU core.
It writes `oc22_adsorption.parquet` / `.csv` (one row per system) and
`structures/<sid>.json` (relaxed adslab, pymatgen `Structure` as monty JSON, with
per-site `tags`: 0 = sub-surface, 1 = surface, 2 = adsorbate).

## Selection

| step | systems |
|---|---|
| OC22 relaxations (43,189 adslabs + 19,142 clean slabs) | 62,331 |
| adslabs with ≥1 adsorbate, Materials Project (`mp-`) bulk, linked clean slab | 35,718 |
| relaxed energy available for both the adslab and its clean slab¹ | 27,689 |
| minus systems whose relaxed structure duplicates another system's² | **27,682** |

¹ From the IS2RE-Total LMDBs; test-split energies are withheld by OC22.
Bulks with retired `mvc-` ids or author-generated rutile prototypes have no
Materials Project entry and are excluded.
² Identical relaxed structures (rejected by MPContribs); see
`DUPLICATE_SIDS_TO_DROP` in `build_dataset.py`.

## Adsorption energy

    adsorptionEnergy             = E(adslab) − E(clean slab) − nads · E_gas(adsorbate)
    adsorptionEnergyPerAdsorbate = adsorptionEnergy / nads

E(adslab), E(clean slab): relaxed DFT total energies (`y_relaxed`) from OC22.
E_gas is the sum of per-element references from OC22 SI Table S9 (eV):
μ_H = ½E(H₂) = −3.386, μ_O = E(H₂O) − E(H₂) = −7.459, μ_C = E(CO) − μ_O = −7.332,
μ_N = ½E(N₂) = −8.309. For `nads > 1`, `adsorptionEnergy` is the integral
adsorption energy of all placements; the per-adsorbate column is the coverage
average (the two are equal for `nads = 1`).

## Verification

Run on the files in `SHA256SUMS` with the versions in `requirements.txt`,
`build_dataset.py` reproduces the published dataset exactly: the same 27,682
systems, bitwise-identical energies and adsorption energies, and identical
structures and tags. `upload_mpcontribs.py --dry-run` reproduces the published
trajectory attachments (all frames, energies, forces and metadata identical,
including relaxations that fall back to every 5th frame).

The published attachments of the 16,513 `nads = 1` systems lack the
redundant `nads` key inside the `.json.gz` (it was added to the attachment
format later). `upload_mpcontribs.py` writes it for every system. The queryable
`nads` column is present for all systems either way.

Three systems have unphysical adsorption energies (> 100 eV per adsorbate:
sids 32536, 71029, 78472). These come from the OC22 source energies and are kept as released.
