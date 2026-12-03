"""Read the matched Yao atlas count matrix and Allen cell annotations."""
import h5py
import numpy as np
import pandas as pd

from atlas_counts import GENES, strings, summarize

MATRIX = "WMB-10Xv2-TH"


MOUSE_LABELS = {
    "Astrocyte": "Astrocyte",
    "OPC": "OPC",
    "Oligodendrocyte": "Oligodendrocyte",
}


ASTRO = {"285 Astro-CB NN", "286 Astro-NT NN", "287 Astro-TE NN",
         "288 Astro-OLF NN"}


def read_annotations(path, matrix_label, region_acronym):
    fields = ["cell_label", "matrix_label", "region_of_interest_acronym", "subclass", "donor_label"]
    parts = pd.read_csv(path, usecols=fields, chunksize=250_000)
    meta = pd.concat([part.loc[part.matrix_label.eq(matrix_label) &
                               part.region_of_interest_acronym.eq(region_acronym)] for part in parts])
    assert not meta.empty and meta.cell_label.is_unique
    categories = {label: "Astrocyte" for label in ASTRO}
    categories.update({"294 OPC NN": "OPC", "295 Oligo NN": "Oligodendrocyte"})
    meta["type"] = meta.subclass.map(categories)
    return meta.dropna(subset=["type", "donor_label"]).set_index("cell_label")


def analyze_mouse(path, annotation_path, matrix_label=MATRIX, region_acronym="TH"):
    meta = read_annotations(annotation_path, matrix_label, region_acronym)
    with h5py.File(path, "r") as atlas:
        obs = atlas["obs"]
        barcodes = strings(obs, obs.attrs["_index"])
        assert len(barcodes) == len(set(barcodes))
        assert meta.index.isin(barcodes).all()
        aligned = meta.reindex(barcodes)
        kept_rows = np.flatnonzero(aligned.type.notna().to_numpy())
        symbols = strings(atlas["var"], "gene_symbol")
        targets = np.array([np.flatnonzero(np.char.upper(symbols.astype(str)) == gene).item()
                            for gene in GENES])
        lookup = np.full(len(symbols), -1, dtype=np.int8)
        lookup[targets] = np.arange(len(GENES))
        matrix = atlas["X"]
        assert matrix.attrs["encoding-type"] == "csr_matrix"
        ptr = matrix["indptr"][:]
        assert len(ptr) == len(barcodes) + 1 and ptr[-1] == len(matrix["data"])
        # Align sparse matrix row positions to the selected, annotated cells.
        destination = np.full(len(barcodes), -1, dtype=int)
        destination[kept_rows] = np.arange(len(kept_rows))
        detection = np.zeros((len(kept_rows), len(GENES)), dtype=bool)
        for lo in range(0, len(barcodes), 2000):
            hi = min(lo + 2000, len(barcodes))
            if not np.any(destination[lo:hi] >= 0):
                continue
            start, stop = ptr[lo], ptr[hi]
            columns = lookup[matrix["indices"][start:stop]]
            hits = np.flatnonzero(columns >= 0)
            rows = np.searchsorted(ptr[lo + 1:hi + 1], start + hits, side="right") + lo
            selected = destination[rows] >= 0
            hits, rows = hits[selected], rows[selected]
            counts = matrix["data"][start:stop][hits]
            assert np.all((counts >= 0) & (np.floor(counts) == counts))
            np.logical_or.at(detection, (destination[rows], columns[hits]), counts > 0)
    annotation = aligned.iloc[kept_rows].reset_index(drop=True)
    types = annotation.groupby(["type", "donor_label"]).type.transform("size").ge(20)
    rows = summarize(pd.DataFrame(detection, columns=GENES).loc[types],
                     annotation.loc[types, "type"], MOUSE_LABELS, annotation.loc[types, "donor_label"])
    return rows
