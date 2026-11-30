#!/usr/bin/env python
"""Build the OC22 adsorption-energy dataset published on MPContribs
(project `open_catalyst_2022`) from the public Open Catalyst 2022 release.

Steps
  1. Select adsorbate+slab systems from oc22_metadata.pkl:
       nads >= 1, bulk_id is a Materials Project id ("mp-"), has a linked
       clean slab (slab_sid).
  2. Read relaxed total energies (y_relaxed), relaxed positions and per-atom
     tags from the IS2RE-Total LMDBs. Keep systems for which BOTH the adslab and
     its clean slab have y_relaxed (train/val splits; test labels are withheld).
  3. Adsorption energy, with OC22 gas-phase references (GAS_REF below):
       adsorptionEnergy             = E_adslab - E_slab - nads * E_gas(adsorbate)
       adsorptionEnergyPerAdsorbate = adsorptionEnergy / nads
  4. Drop 7 systems whose relaxed structure is identical to another system's.

Output (in --out):
  oc22_adsorption.parquet (+ .csv)  one row per system (27,682 rows)
  structures/<sid>.json             relaxed adslab as a pymatgen Structure
                                    (monty JSON) with site_properties["tags"]:
                                    0 = sub-surface, 1 = surface, 2 = adsorbate

Usage:
  python build_dataset.py --data-root /path/to/oc22  [--out DIR] [--limit N]
"""
import argparse
import glob
import hashlib
import json
import os
import pickle

import pandas as pd
from monty.json import MontyEncoder
from pymatgen.core import Composition, Structure

SPLITS = ["train", "val_id", "val_ood", "test_id", "test_ood"]
LMDB_GLOB = "is2res_total_train_val_test_lmdbs/data/oc22/is2re-total/{split}/data.*.lmdb"
TAG_ADS = 2

# Per-element gas-phase reference energies (eV), OC22 SI Table S9
# (Tran et al., ACS Catal. 2023, doi:10.1021/acscatal.2c05426), VASP PBE(+U):
#   mu_H = E(H2)/2,  mu_O = E(H2O) - E(H2),  mu_C = E(CO) - mu_O,  mu_N = E(N2)/2
GAS_REF = {"H": -3.386, "O": -7.459, "C": -7.332, "N": -8.309}

# Elemental composition of the 9 OC22 adsorbate species (one placement)
ADS_COMPOSITION = {
    "H": {"H": 1}, "O": {"O": 1}, "C": {"C": 1}, "N": {"N": 1},
    "OH": {"O": 1, "H": 1}, "O2": {"O": 2}, "CO": {"C": 1, "O": 1},
    "H2O": {"H": 2, "O": 1}, "HO2": {"H": 1, "O": 2},
}

# Systems that relaxed to a structure identical to another system's. The
# MPContribs client rejects duplicate structures, so one sid of each pair is
# dropped. For these 5 pairs, which sid survived was fixed by the order of the
# original (v1) upload; they are listed explicitly so the published sid set is
# reproduced exactly. Any other duplicates (2 in the published build) are
# resolved by keeping the lowest sid -- see drop_duplicates().
#   mpid         ads  hkl      kept   dropped
#   mp-1096875   HO2  (0,1,0)  78376  70841
#   mp-1096875   CO   (0,1,0)  74279  71030
#   mp-561277    C    (0,0,1)  83583  83214
#   mp-28996     O2   (0,0,1)  75261  77977
#   mp-997084    N    (1,3,1)  43726  41966
DUPLICATE_SIDS_TO_DROP = {70841, 71030, 83214, 77977, 41966}


def _f(rec, name):
    """Read a field from an (old) torch_geometric Data pickle without accessors."""
    return rec.__dict__[name]


def _scalar(x):
    try:
        return float(x.item())
    except AttributeError:
        return float(x)


def egas(adsorbate):
    """Gas-phase reference energy (eV) of one adsorbate placement."""
    return sum(GAS_REF[el] * n for el, n in ADS_COMPOSITION[adsorbate].items())


def read_lmdbs(data_root, adslab_sids, slab_sids):
    """One pass over all LMDB shards -> ({adslab sid: record}, {slab sid: E})."""
    import lmdb  # records unpickle into torch_geometric Data objects
    ads_rec, slab_E = {}, {}
    for split in SPLITS:
        for shard in sorted(glob.glob(os.path.join(data_root, LMDB_GLOB.format(split=split)))):
            env = lmdb.open(shard, subdir=False, readonly=True, lock=False,
                            readahead=False, meminit=False)
            with env.begin() as txn:
                for i in range(pickle.loads(txn.get(b"length"))):
                    rec = pickle.loads(txn.get(str(i).encode()))
                    d = rec.__dict__
                    if d.get("y_relaxed") is None:      # test splits: label withheld
                        continue
                    sid = int(d["sid"])
                    if sid in adslab_sids:
                        ads_rec[sid] = rec
                    if sid in slab_sids:
                        slab_E[sid] = _scalar(d["y_relaxed"])
            env.close()
    return ads_rec, slab_E


def relaxed_structure(rec):
    """Relaxed adslab Structure with per-site tags (0/1/2) from an LMDB record."""
    tags = [int(t) for t in _f(rec, "tags").numpy().ravel()]
    return Structure(
        lattice=_f(rec, "cell").numpy().reshape(3, 3),
        species=[int(z) for z in _f(rec, "atomic_numbers").numpy().ravel()],
        coords=_f(rec, "pos_relaxed").numpy(),
        coords_are_cartesian=True,
        site_properties={"tags": tags},
    )


def drop_duplicates(df, digests):
    """Drop DUPLICATE_SIDS_TO_DROP, then any remaining structure duplicates
    (identical serialized structure), keeping the lowest sid."""
    df = df[~df["sid"].isin(DUPLICATE_SIDS_TO_DROP)]
    seen, drop = {}, []
    for sid in sorted(df["sid"]):
        keeper = seen.setdefault(digests[sid], sid)
        if keeper != sid:
            drop.append(sid)
            print(f"    sid {sid}: structure identical to sid {keeper} -> dropped")
    return df[~df["sid"].isin(drop)].reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-root", default=os.environ.get("OC22_DATA_ROOT", "."),
                    help="directory holding the OC22 downloads (default: $OC22_DATA_ROOT or .)")
    ap.add_argument("--out", default=None,
                    help="output directory (default: <data-root>/oc22_dataset)")
    ap.add_argument("--limit", type=int, default=None,
                    help="only process the first N candidate systems (quick test)")
    args = ap.parse_args()
    out = args.out or os.path.join(args.data_root, "oc22_dataset")
    os.makedirs(os.path.join(out, "structures"), exist_ok=True)

    # 1. metadata filters
    md = pickle.load(open(os.path.join(args.data_root, "oc22_metadata.pkl"), "rb"))
    cand = {sid: v for sid, v in md.items()
            if "ads_symbols" in v
            and v["nads"] >= 1
            and v["bulk_id"].startswith("mp-")
            and v.get("slab_sid") is not None}
    if args.limit:
        cand = dict(list(cand.items())[:args.limit])
    print(f"[1] adslabs with nads>=1, mp- bulk, linked clean slab: {len(cand)}")

    # 2. relaxed energies + structures; require adslab AND clean-slab energy
    ads_rec, slab_E = read_lmdbs(args.data_root, set(cand),
                                 {v["slab_sid"] for v in cand.values()})
    rows, digests = [], {}
    for sid, v in cand.items():
        if sid not in ads_rec or v["slab_sid"] not in slab_E:
            continue
        rec = ads_rec[sid]
        struct = relaxed_structure(rec)
        js = json.dumps(struct.as_dict(), cls=MontyEncoder)
        digests[sid] = hashlib.md5(js.encode()).hexdigest()
        with open(os.path.join(out, "structures", f"{sid}.json"), "w") as fh:
            fh.write(js)
        h, k, l = v["miller_index"]
        rows.append({
            "identifier":      f"oc22_{sid}",
            "sid":             int(sid),
            "formula":         struct.composition.reduced_formula,   # adslab
            "mpid":            v["bulk_id"],
            "bulkFormula":     Composition(v["bulk_symbols"]).reduced_formula,
            "adsorbate":       v["ads_symbols"],
            "nads":            int(v["nads"]),
            "h": int(h), "k": int(k), "l": int(l),
            "natoms":          len(struct),
            "nAdsorbateAtoms": sum(t == TAG_ADS for t in struct.site_properties["tags"]),
            "slabSid":         int(v["slab_sid"]),
            "adslabEnergy":    _scalar(_f(rec, "y_relaxed")),          # eV
            "cleanSlabEnergy": slab_E[v["slab_sid"]],                  # eV
        })
    df = pd.DataFrame(rows)
    print(f"[2] with relaxed energy for adslab and clean slab: {len(df)}")

    # 3. adsorption energies (eV)
    df["adsorptionEnergy"] = (df["adslabEnergy"] - df["cleanSlabEnergy"]
                              - df["nads"] * df["adsorbate"].map(egas))
    df["adsorptionEnergyPerAdsorbate"] = df["adsorptionEnergy"] / df["nads"]

    # 4. duplicate structures
    n = len(df)
    df = drop_duplicates(df, digests)
    for sid in set(digests) - set(df["sid"]):
        os.remove(os.path.join(out, "structures", f"{sid}.json"))
    print(f"[3] after dropping duplicate structures: {len(df)} (-{n - len(df)})")

    df.to_parquet(os.path.join(out, "oc22_adsorption.parquet"), index=False)
    df.to_csv(os.path.join(out, "oc22_adsorption.csv"), index=False)
    print(f"[4] wrote {out}/oc22_adsorption.parquet/.csv and structures/<sid>.json "
          f"({len(df)} systems, {df['mpid'].nunique()} bulks)")


if __name__ == "__main__":
    main()
