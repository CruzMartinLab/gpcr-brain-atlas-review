"""Test age and sex associations in donor-level DLPFC OPC detection rates."""

import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import patsy
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

GENES = ["GPRC5B", "GPR17", "GPR37L1", "MLC1", "AQP4", "HEPACAM"]
OUTCOMES = GENES + ["GPCR_triple"]
AGE = "cr(age, df=3, constraints='center')"
SEX = "C(Sex, Treatment(reference='Male'))"


def donor_data(atlas, extraction, metadata):
    with np.load(extraction) as data, h5py.File(atlas, "r") as handle:
        assert list(data["genes"]) == GENES
        obs = handle["obs"]
        codes = obs["donor_id/codes"][:]
        assert (codes >= 0).all()
        assert np.array_equal(obs["donor_id/categories"].asstr()[:][codes], data["donor"])
        opc = data["cls"] == "OPC"
        detected = data["data"][opc] > 0
        nuclei = pd.DataFrame(detected, columns=GENES)
        nuclei["GPCR_triple"] = detected[:, :3].all(axis=1)
        nuclei["donor"] = data["donor"][opc]
        ptr = handle["raw/X/indptr"][:]
        nuclei["depth"] = np.diff(ptr)[opc]
        # Exclude all six target genes from the detection-depth proxy.
        nuclei["depth"] -= detected.sum(axis=1)
        nuclei["atlas_age"] = data["age"][opc]
    grouped = nuclei.groupby("donor")
    assert grouped.atlas_age.nunique().eq(1).all()
    donor = grouped[OUTCOMES].mean().mul(100)
    donor["n_opc"] = grouped.size()
    donor["log_depth"] = np.log(grouped.depth.median())
    donor["atlas_age"] = grouped.atlas_age.first()
    clinical = pd.read_csv(metadata, usecols=["anonymID", "Age_rounded", "Sex", "PMI", "pH", "Brain_bank"])
    donor = donor.join(clinical.set_index("anonymID", verify_integrity=True), how="left")
    assert donor[["Age_rounded", "Sex", "Brain_bank", "PMI"]].notna().all().all()
    # Keep the age top-code used by the H5AD and verify the demographic merge within age bands.
    donor["age"] = pd.to_numeric(donor.atlas_age.str.rstrip("+"))
    bins = [-1, 20, 40, 60, np.inf]
    assert pd.cut(donor.age, bins, right=False).equals(pd.cut(donor.Age_rounded, bins, right=False))
    return donor.loc[donor.n_opc.ge(20)].dropna(subset=["pH", "log_depth"])


def test(data, technical):
    terms = ["C(Brain_bank)", "PMI", "pH"]
    if technical:
        terms.append("log_depth")
    results = []
    for outcome in OUTCOMES:
        model = smf.ols(f"{outcome} ~ {AGE} + {SEX} + " + " + ".join(terms), data=data).fit(
            cov_type="HC3", use_t=True
        )
        design = model.model.data.design_info
        contrasts = np.eye(len(model.params))
        age_p = float(model.f_test(contrasts[design.term_name_slices[AGE]]).pvalue)
        sex_contrast = contrasts[design.term_name_slices[SEX]]
        sex_test = model.t_test(sex_contrast)
        age_rows = data.iloc[[0, 0]].copy()
        age_rows["age"] = [25, 75]
        age_design = np.asarray(patsy.build_design_matrices([design], age_rows)[0])
        age_test = model.t_test(age_design[1] - age_design[0])
        results.append({
            "outcome": outcome, "age_p": age_p, "sex_p": float(sex_test.pvalue),
            "age_pp": age_test.effect.item(), "age_low": age_test.conf_int()[0, 0],
            "age_high": age_test.conf_int()[0, 1], "sex_pp": sex_test.effect.item(),
            "sex_low": sex_test.conf_int()[0, 0], "sex_high": sex_test.conf_int()[0, 1],
        })
    results = pd.DataFrame(results).set_index("outcome")
    results[["age_q", "sex_q"]] = multipletests(
        results[["age_p", "sex_p"]].to_numpy().ravel(), method="fdr_bh"
    )[1].reshape(-1, 2)
    return results


def test_interactions(donor):
    """Test age-by-sex interactions as a separate exploratory family."""
    pvalues = []
    for outcome in OUTCOMES:
        model = smf.ols(
            f"{outcome} ~ {AGE} * {SEX} + C(Brain_bank) + PMI + pH + log_depth",
            data=donor,
        ).fit(cov_type="HC3", use_t=True)
        terms = model.model.data.design_info.term_name_slices
        interaction = np.eye(len(model.params))[terms[f"{AGE}:{SEX}"]]
        pvalues.append(float(model.f_test(interaction).pvalue))
    qvalues = multipletests(pvalues, method="fdr_bh")[1]
    return pd.DataFrame({"p": pvalues, "q": qvalues}, index=OUTCOMES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("atlas", "extraction", "metadata"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    donor = donor_data(args.atlas, args.extraction, args.metadata)
    print("\nExploratory age-by-sex interactions")
    print(test_interactions(donor).to_string(float_format=lambda x: f"{x:.5g}"))
    for label, data, technical in [
        ("Primary lifespan", donor, True),
        ("Sensitivity without detection-depth proxy", donor, False),
        ("Sensitivity adults ≥20", donor.loc[donor.age.ge(20)], True),
    ]:
        print(f"\n{label} | {len(data)} donors | {data.n_opc.sum():,} OPC nuclei")
        print(data.groupby(["Brain_bank", "Sex"]).size().to_string())
        print(test(data, technical).to_string(float_format=lambda x: f"{x:.5g}"))


if __name__ == "__main__":
    main()
