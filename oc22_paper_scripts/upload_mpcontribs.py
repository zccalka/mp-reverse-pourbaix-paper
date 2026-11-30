#!/usr/bin/env python
"""Upload the dataset built by build_dataset.py to MPContribs
(project `open_catalyst_2022`).

One contribution per system:
  identifier   "oc22_<sid>"
  formula      reduced formula of the adslab
  data         the 14 columns in COLUMN_UNITS
  structure    relaxed adslab with site_properties["tags"] (0/1/2)
  attachment   <sid>.json.gz: the full DFT relaxation trajectory as a pymatgen
               Trajectory (per-frame energy + forces) plus tags, Miller index,
               adsorbate, nads, bulk_id and sid. Relaxations too large for the
               MPContribs attachment limit keep every 5th frame (+ the last).

Needs the OC22 trajectories (download_data.sh) and, unless --dry-run, an
MPContribs API key in $MP_API_KEY. Attachments are cached in
<dataset>/attachments/ so an interrupted run resumes without rebuilding.

Usage:
  python upload_mpcontribs.py --data-root DIR --dry-run --limit 3   # no network
  python upload_mpcontribs.py --data-root DIR                       # full upload
"""
import argparse
import gzip
import json
import os
import pickle
import sys
from pathlib import Path

import pandas as pd
from ase.io import read as ase_read
from monty.json import MontyDecoder, MontyEncoder
from pymatgen.core.trajectory import Trajectory
from pymatgen.io.ase import AseAtomsAdaptor

PROJECT = "open_catalyst_2022"
PROJECT_META = dict(
    title="Open Catalyst 2022 (OC22)",
    authors="L. Karlsson",
    url="https://doi.org/10.1021/acscatal.2c05426",
    description=(
        "Open Catalyst 2022 (OC22) oxide adslab dataset contributed to MPContribs. Each "
        "contribution is one relaxed surface+adsorbate system (mp- bulk) with per-site "
        "slab/adsorbate tags (0=sub-surface, 1=surface, 2=adsorbate), relaxed DFT total "
        "energies, and adsorption energies computed via gas-phase references "
        "(H2/H2O/N2/CO), using spin-polarized PBE with Hubbard U corrections applied only "
        "to systems containing certain transition metals (Co, Cr, Fe, Mn, Mo, Ni, V, W). "
        "Systems may hold multiple adsorbate placements (nads >= 1): adsorptionEnergy is "
        "the integral adsorption energy of all nads placements relative to the clean slab, "
        "and adsorptionEnergyPerAdsorbate is that value divided by nads (a coverage "
        "average, not the differential per-added-adsorbate energy; the two columns coincide "
        "for nads=1). 9 adsorbate species. OC22 as published comprises 62,331 DFT "
        "relaxations, of which 43,189 are adsorbate+slab systems and the remaining 19,142 "
        "are bare clean slabs — so the pool of contributable adslabs is 43,189, not the "
        "~62 k headline figure. This release covers the 27,682 of those 43,189 adslabs "
        "with a resolvable Materials Project bulk and relaxed energies for both the system "
        "and its clean-slab reference (train/validation splits; test-set energies are "
        "withheld); clean slabs serve as references and are not contributed separately, "
        "and bulks lacking a corresponding MP structure are excluded. Source: Tran et al., "
        "ACS Catalysis (2023). https://doi.org/10.1021/acscatal.2c05426"
    ),
)

# data columns -> unit (None = string, "" = dimensionless)
COLUMN_UNITS = {
    "mpid": None, "bulkFormula": None, "adsorbate": None,
    "nads": "", "h": "", "k": "", "l": "", "natoms": "", "nAdsorbateAtoms": "",
    "slabSid": "",
    "adslabEnergy": "eV", "cleanSlabEnergy": "eV",
    "adsorptionEnergy": "eV", "adsorptionEnergyPerAdsorbate": "eV",
}

MAX_ATTACHMENT_BYTES = 2_516_582   # MPContribs per-attachment limit
STRIDE = 5                         # frame stride when the full trajectory is too large
CHUNK = 500                        # contributions per submit call (bounds memory)


def trajectory_blob(frames, structs, tags, v, sid, idx):
    """gzipped monty-JSON payload for the frames in idx."""
    sel = [structs[i] for i in idx]
    for s in sel:
        s.add_site_property("tags", tags)
    props = [{"energy": float(frames[i].calc.results["energy"]),
              "forces": frames[i].calc.results["forces"].tolist()} for i in idx]
    payload = {
        "trajectory": Trajectory.from_structures(sel, constant_lattice=True,
                                                 frame_properties=props),
        "tags": tags,
        "surface_miller_indices": list(v["miller_index"]),
        "adsorbate_symbols": v["ads_symbols"],
        "nads": int(v["nads"]),
        "bulk_id": v["bulk_id"],
        "sid": sid,
    }
    return gzip.compress(json.dumps(payload, cls=MontyEncoder).encode())


def build_attachment(sid, tags, v, traj_dir, cache_dir):
    out = cache_dir / f"{sid}.json.gz"
    if out.exists():
        return out
    frames = ase_read(str(traj_dir / f"{v['traj_id']}.traj"), index=":")
    structs = [AseAtomsAdaptor.get_structure(a) for a in frames]
    blob = trajectory_blob(frames, structs, tags, v, sid, range(len(frames)))
    if len(blob) > MAX_ATTACHMENT_BYTES:
        idx = list(range(0, len(frames), STRIDE))
        if idx[-1] != len(frames) - 1:
            idx.append(len(frames) - 1)
        blob = trajectory_blob(frames, structs, tags, v, sid, idx)
    out.write_bytes(blob)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-root", default=os.environ.get("OC22_DATA_ROOT", "."),
                    help="directory holding the OC22 downloads (default: $OC22_DATA_ROOT or .)")
    ap.add_argument("--dataset", default=None,
                    help="build_dataset.py output directory (default: <data-root>/oc22_dataset)")
    ap.add_argument("--project", default=PROJECT)
    ap.add_argument("--limit", type=int, default=None, help="only the first N rows")
    ap.add_argument("--dry-run", action="store_true",
                    help="build contributions + attachments, print one, do not upload")
    args = ap.parse_args()

    root = Path(args.data_root)
    dataset = Path(args.dataset) if args.dataset else root / "oc22_dataset"
    traj_dir = root / "oc22_trajectories/trajectories/oc22/raw_trajs"
    cache_dir = dataset / "attachments"
    cache_dir.mkdir(exist_ok=True)

    df = pd.read_parquet(dataset / "oc22_adsorption.parquet")
    if args.limit:
        df = df.head(args.limit)
    md = pickle.load(open(root / "oc22_metadata.pkl", "rb"))

    contributions = []
    for i, row in enumerate(df.itertuples(index=False), 1):
        sid = int(row.sid)
        structure = json.loads((dataset / "structures" / f"{sid}.json").read_text(),
                               cls=MontyDecoder)
        data = {}
        for col, unit in COLUMN_UNITS.items():
            val = getattr(row, col)
            data[col] = str(val) if unit is None else (int(val) if unit == "" else f"{float(val)} eV")
        contributions.append({
            "project": args.project,
            "identifier": row.identifier,
            "formula": row.formula,
            "data": data,
            "structures": [structure],
            "attachments": [build_attachment(sid, structure.site_properties["tags"],
                                             md[sid], traj_dir, cache_dir)],
        })
        if i % 1000 == 0:
            print(f"  built {i}/{len(df)}", flush=True)
    print(f"Built {len(contributions)} contributions (attachments in {cache_dir}).")

    if args.dry_run:
        c = dict(contributions[0])
        c["structures"] = f"<{len(c['structures'][0])}-site Structure with tags>"
        c["attachments"] = [str(p) for p in c["attachments"]]
        print(json.dumps(c, indent=2))
        return

    api_key = os.environ.get("MP_API_KEY") or sys.exit("Set MP_API_KEY.")
    from mpcontribs.client import Client
    try:
        Client(apikey=api_key).get_project(args.project)
    except Exception:
        Client(apikey=api_key).create_project(name=args.project, **PROJECT_META)
    client = Client(apikey=api_key, project=args.project)
    client.init_columns(COLUMN_UNITS)
    for s in range(0, len(contributions), CHUNK):
        print(f"Submitting {s + 1}-{min(s + CHUNK, len(contributions))} "
              f"of {len(contributions)}", flush=True)
        client.submit_contributions(contributions[s:s + CHUNK])
    print("Done. New projects start private; publish with client.make_public() "
          "once approved by the MP team.")


if __name__ == "__main__":
    main()
