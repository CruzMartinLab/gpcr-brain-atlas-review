"""Read atlas counts and summarize detection at the mouse or donor level."""
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

GENES = ("GPRC5B", "GPR17", "GPR37L1", "MLC1", "AQP4", "HEPACAM")

PATTERNS = {
    "GPCR pair\nGPR17 undetected": (("GPRC5B", "GPR37L1"), ("GPR17",)),
    "GPCR\ntriple": (GENES[:3], ()),
    "Pair + MLC1\n+ AQP4": (("GPRC5B", "GPR37L1", "MLC1", "AQP4"), ()),
    "Pair + MLC1 + AQP4\n+ HEPACAM": (("GPRC5B", "GPR37L1", "MLC1", "AQP4", "HEPACAM"), ()),
    "All six\ngenes": (GENES, ()),
}


def summarize(frame, labels, groups, donors=None):
    frame = frame.rename(columns=str.upper)
    measures = frame.copy()
    for name, (positive, negative) in PATTERNS.items():
        if set(positive + negative) <= set(frame):
            measures[name] = frame[list(positive)].all(axis=1) & ~frame[list(negative)].any(axis=1)
    rows = []
    for label, name in groups.items():
        mask = np.asarray(labels == label)
        if not mask.any():
            continue
        sub = measures.loc[mask]
        counts = sub.sum()
        # Average within each individual first so larger samples do not carry more weight.
        rates = sub.mean() if donors is None else sub.groupby(np.asarray(donors)[mask]).mean().median()
        rows.append((name, len(sub), None if donors is None else len(set(np.asarray(donors)[mask])),
                     {key: (100 * rates[key], int(counts[key])) for key in sub}))
    return rows


def strings(group, key):
    item = group[key]
    if isinstance(item, h5py.Dataset):
        return item.asstr()[:]
    categories = item["categories"].asstr()[:]
    codes = item["codes"][:]
    return np.append(categories, "")[codes]


def siletti(paths, broad=False):
    frames, metadata = [], []
    mapping = {"Astrocyte": "Astrocyte", "Oligodendrocyte precursor": "OPC",
               "Oligodendrocyte": "Oligodendrocyte", "Ependymal": "Ependymal"}
    for path in paths:
        with h5py.File(path) as f:
            obs = f["obs"]
            label = strings(obs, "supercluster_term")
            if broad:
                cell_types = strings(obs, "cell_type")
                extra = ("Microglia", "Vascular", "Excitatory neurons", "Inhibitory neurons", "Unresolved neurons")
                mapping.update({name: name for name in extra})
                cell_types = pd.Series(cell_types, dtype=str)
                inhibitory = cell_types.str.contains(
                    "interneuron|inhibitory neuron|medium spiny neuron|Purkinje cell|Lamp5 Lhx6"
                ).to_numpy()
                excitatory = cell_types.str.contains(
                    "glutamatergic|excitatory neuron|granule cell|hippocampal CA|unipolar brush"
                ).to_numpy()
                label[cell_types.eq("neuron").to_numpy() & ~np.isin(label, list(mapping))] = "Unresolved neurons"
                label[inhibitory & ~np.isin(label, list(mapping))] = "Inhibitory neurons"
                label[excitatory & ~np.isin(label, list(mapping))] = "Excitatory neurons"
            keep = np.isin(label, list(mapping))
            raw = f["raw"] if "raw" in f else f
            symbols = strings(raw["var"], "feature_name")
            indices = []
            for gene in GENES:
                hits = np.flatnonzero(symbols == gene)
                assert len(hits) == 1, (gene, hits)
                indices.append(hits[0])
            x = raw["X"]
            assert x.attrs["encoding-type"] == "csr_matrix"
            data = x["data"][:]
            assert np.all((data >= 0) & (np.floor(data) == data)), path
            mat = csr_matrix((data, x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
            cell_id = strings(obs, "CellID")[keep]
            frames.append(pd.DataFrame(mat[keep][:, indices].toarray() > 0, columns=GENES, index=cell_id))
            metadata.append(pd.DataFrame({
                "label": label[keep], "donor": strings(obs, "donor_id")[keep],
                "dissection": strings(obs, "dissection")[keep],
            }, index=cell_id))
    frame = pd.concat(frames)
    meta = pd.concat(metadata)
    assert frame.index.is_unique and meta.donor.ne("").all()
    print("Siletti nuclei by donor, dissection and label\n", meta.groupby(["dissection", "donor", "label"]).size())
    for donor, donor_meta in meta.groupby("donor"):
        print(f"Human donor {donor} GPCR pair and triple")
        for label, n, _, results in summarize(frame.loc[donor_meta.index], donor_meta.label, mapping):
            print(label, n, *(results[key] for key in list(PATTERNS)[:2]))
    return summarize(frame, meta.label, mapping, meta.donor)


def lifespan(path, donor_metadata=None):
    """Summarize detection using the donor as the unit of replication."""
    groups = {"Astro": "Astrocytes", "OPC": "OPCs", "Oligo": "Oligodendrocytes",
              "EN": "Excitatory neurons", "IN": "Inhibitory neurons",
              "Immune": "Immune cells", "Endo": "Endothelial cells", "Mural": "Mural cells"}
    bands = ("Under 20", "20–39", "40–59", "60 and older")
    with np.load(path) as atlas:
        assert tuple(atlas["genes"]) == GENES
        frame = pd.DataFrame(atlas["data"] > 0, columns=GENES)
        meta = pd.DataFrame({name: atlas[name] for name in ("donor", "age", "cls", "source")})
    assert set(meta.cls) == set(groups) and meta.donor.ne("").all()
    meta["age"] = pd.to_numeric(meta.age.str.rstrip("+"))
    assert meta.groupby("donor").age.nunique().eq(1).all()
    meta["band"] = pd.cut(meta.age, [-1, 20, 40, 60, np.inf], labels=bands, right=False)
    assert meta.band.notna().all()

    if donor_metadata:
        demographics = pd.read_csv(donor_metadata, usecols=["anonymID", "Sex", "Age_rounded"])
        demographics = demographics.set_index("anonymID", verify_integrity=True)
        assert set(meta.donor) == set(demographics.index)
        assert set(demographics.Sex) == {"Female", "Male"}
        ages = meta.groupby("donor").age.first()
        reported_ages = pd.to_numeric(demographics.Age_rounded.astype(str).str.rstrip("+")).reindex(ages.index)
        assert pd.cut(ages, [-1, 20, 40, 60, np.inf], right=False).equals(
            pd.cut(reported_ages, [-1, 20, 40, 60, np.inf], right=False)
        )
        meta["sex"] = meta.donor.map(demographics.Sex)

    enough_nuclei = meta.groupby(["donor", "cls"]).cls.transform("size").ge(20)
    meta = meta.loc[enough_nuclei]
    frame = frame.loc[enough_nuclei]
    overall = summarize(frame, meta.cls, groups, meta.donor)
    age_sections = []
    for band in bands:
        keep = meta.band.eq(band)
        subset = meta.loc[keep]
        rows = summarize(frame.loc[keep], subset.cls, groups, subset.donor)
        eligible = [row for row in rows if row[2] >= 10]
        if eligible:
            age_sections.append((f"DLPFC lifespan\n{band} years", eligible))
    sex_sections = []
    if donor_metadata:
        for band in bands:
            band_rows = {}
            for sex in ("Female", "Male"):
                keep = meta.band.eq(band) & meta.sex.eq(sex)
                subset = meta.loc[keep]
                band_rows[sex] = summarize(frame.loc[keep], subset.cls, groups, subset.donor)
            supported = set.intersection(*({row[0] for row in rows if row[2] >= 10}
                                          for rows in band_rows.values()))
            for sex, rows in band_rows.items():
                eligible = [row for row in rows if row[0] in supported]
                if eligible:
                    sex_sections.append((f"{band} years\n{sex}", eligible))
    return overall, age_sections, sex_sections
