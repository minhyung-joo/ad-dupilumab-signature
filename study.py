"""GSE130588 cohort construction and within-biopsy percentile ranks."""
import csv
import gzip
import numpy as np
import pandas as pd

from fetch import MATRIX, PLATFORM

GENES = ["ACTB", "GYS1", "SLC7A11", "MYH9"]
ARMS = ["Dupilumab", "Placebo"]


def metadata():
    """Index by GEO sample accession. Skip healthy volunteers."""
    fields = []
    with gzip.open(MATRIX, "rt") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!Sample_geo_accession":
                ids = row[1:]
            if row[0] == "!Sample_characteristics_ch1":
                fields.append(row[1:])
            if row[0] == "!series_matrix_table_begin":
                header = next(stream).strip().replace('"', '').split("\t")[1:]
                if header != ids or len(ids) != len(set(ids)):
                    raise ValueError("Matrix and sample accessions disagree or repeat")
                break

    records = [dict(v.split(": ", 1) for v in values if ": " in v)
               for values in zip(*fields, strict=True)]
    frame = pd.DataFrame(records, index=ids)
    frame = frame.loc[frame.treatment.isin(ARMS),
                      ["subject id", "treatment", "time", "tissue", "easi"]]
    frame.columns = ["person", "arm", "week", "skin", "easi"]
    if frame.person.isin(["", "NA"]).any() or frame.person.isna().any():
        raise ValueError("Missing participant")
    if frame.groupby("person").arm.nunique().max() > 1:
        raise ValueError("Treatment labels disagree within participant")
    return frame


def paired_samples(meta, first, second):
    """Return exact patient matches for two (week, skin) tuples."""
    def visit(key):
        subset = meta.loc[(meta.week == key[0]) & (meta.skin == key[1])]
        visits = subset.assign(sample=subset.index).set_index(["person", "arm"])
        if not visits.index.is_unique:
            raise ValueError(f"Duplicate visit for {key}")
        return visits["sample"]

    return pd.concat([visit(first).rename("first"), visit(second).rename("second")],
                     axis=1, join="inner").sort_index()


def annotation():
    mapping = {}
    with gzip.open(PLATFORM, "rt") as stream:
        for line in stream:
            if line.startswith("!platform_table_begin"):
                break
        for row in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["ID"].startswith("!platform_table_end"):
                break
            symbol = row["Gene symbol"].strip()
            if symbol and symbol != "---" and "///" not in symbol and not row["ID"].startswith("AFFX-"):
                mapping[row["ID"]] = symbol
    return pd.Series(mapping, name="gene")


def expression(sample_ids):
    """Read only selected expression columns, then take each symbol's median."""
    selected = list(sample_ids)
    if not selected or len(selected) != len(set(selected)):
        raise ValueError("Require unique, nonempty sample selection")
    with gzip.open(MATRIX, "rt") as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
        probes = pd.read_csv(stream, sep="\t", usecols=["ID_REF", *selected],
                             index_col="ID_REF", comment="!")
    if not probes.index.is_unique or not np.isfinite(probes.to_numpy()).all():
        raise ValueError("Repeated probe IDs or invalid expression values")
    symbols = annotation().reindex(probes.index)
    return probes.groupby(symbols).median()


def component_ranks(genes):
    """Rank all mapped genes within each sample before subsetting."""
    if not genes.index.is_unique or not np.isfinite(genes.to_numpy()).all():
        raise ValueError("Require unique genes and finite expression")
    ranks = (genes.rank(axis=0, method="average") - 0.5) / len(genes)
    return ranks.loc[GENES].T


def differences(pairs, scores):
    """Subtract first from second without aligning on discordant biopsy IDs."""
    delta = pairs["second"].map(scores) - pairs["first"].map(scores)
    if not np.isfinite(delta).all():
        raise ValueError("Missing or invalid paired score")
    return delta
