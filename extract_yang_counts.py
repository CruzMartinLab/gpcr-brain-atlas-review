"""Extract six columns of raw RNA counts from the Yang lifespan H5AD."""
import argparse
from pathlib import Path

import h5py
import numpy as np

GENES = ("GPRC5B", "GPR17", "GPR37L1", "MLC1", "AQP4", "HEPACAM")


def read_labels(field):
    """Decode either plain strings or H5AD categorical labels."""
    if isinstance(field, h5py.Dataset):
        return field.asstr()[:]
    return np.append(field["categories"].asstr()[:], "")[field["codes"][:]]


def extract(atlas_path, output_path):
    with h5py.File(atlas_path, "r") as atlas:
        # Verify that the raw and annotated gene tables use the same column order.
        assert np.array_equal(read_labels(atlas["raw/var/featurekey"]),
                              read_labels(atlas["var/featurekey"]))
        symbols = read_labels(atlas["var/gene_name"])
        target_columns = [np.flatnonzero(symbols == gene).item() for gene in GENES]
        target_index = np.full(len(symbols), -1, dtype=np.int8)
        target_index[target_columns] = np.arange(len(GENES))

        matrix = atlas["raw/X"]
        row_offsets = matrix["indptr"][:]
        assert matrix.attrs["encoding-type"] == "csr_matrix"
        assert row_offsets[-1] == len(matrix["data"])
        metadata = {
            output_name: np.asarray(read_labels(atlas["obs"][field]), dtype=str)
            for output_name, field in (
                ("donor", "donor_id"), ("age", "age"), ("cls", "class"), ("source", "source")
            )
        }
        n_nuclei = len(row_offsets) - 1
        assert all(len(values) == n_nuclei for values in metadata.values())
        counts = np.zeros((n_nuclei, len(GENES)), dtype=np.uint32)

        # Read blocks of sparse rows so the full atlas matrix stays on disk.
        for first_row in range(0, n_nuclei, 5000):
            next_row = min(first_row + 5000, n_nuclei)
            start, stop = row_offsets[first_row], row_offsets[next_row]
            columns = target_index[matrix["indices"][start:stop]]
            hits = np.flatnonzero(columns >= 0)
            rows = np.searchsorted(
                row_offsets[first_row + 1:next_row + 1], start + hits, side="right"
            ) + first_row
            values = matrix["data"][start:stop][hits]
            assert np.all((values >= 0) & (values == np.floor(values)))
            np.add.at(counts, (rows, columns[hits]), values.astype(np.uint32))
            if first_row % 100000 == 0:
                print(f"Read {next_row:,} of {n_nuclei:,} nuclei", flush=True)

    np.savez_compressed(output_path, data=counts, genes=GENES, **metadata)
    print(f"Saved {len(GENES)} genes for {n_nuclei:,} nuclei to {output_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.atlas, args.output)


if __name__ == "__main__":
    main()
