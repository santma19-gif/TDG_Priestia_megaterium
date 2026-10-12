from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/genome_comparison/mmseqs"

NBRC_FASTA = ROOT / "data/genomes/NBRC_15308/protein.faa"
DSM_FASTA = (
    ROOT
    / "data/genomes/DSM_319/download/ncbi_dataset/data/"
    / "GCA_000025805.1/protein.faa"
)

COLUMNS = [
    "query", "target", "pident", "alnlen",
    "qstart", "qend", "tstart", "tend",
    "evalue", "bits",
]


def fasta_lengths(path):
    lengths = {}
    current_id = None
    current_length = 0

    with path.open() as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    lengths[current_id] = current_length

                current_id = line[1:].split()[0]
                current_length = 0
            else:
                current_length += len(line)

    if current_id is not None:
        lengths[current_id] = current_length

    return lengths


def load_hits(path, query_lengths, target_lengths):
    df = pd.read_csv(path, sep="\t", names=COLUMNS)

    df["qcov_pct"] = (
        (df["qend"] - df["qstart"] + 1)
        / df["query"].map(query_lengths)
        * 100
    )
    df["tcov_pct"] = (
        (df["tend"] - df["tstart"] + 1)
        / df["target"].map(target_lengths)
        * 100
    )

    if df[["qcov_pct", "tcov_pct"]].isna().any().any():
        raise ValueError(
            f"Protein IDs not found in FASTA files for {path.name}"
        )

    return df


def best_hit_per_query(df):
    return (
        df.sort_values(
            ["query", "bits", "evalue", "pident", "alnlen"],
            ascending=[True, False, True, False, False],
            kind="mergesort",
        )
        .drop_duplicates("query")
        .copy()
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    nbrc_lengths = fasta_lengths(NBRC_FASTA)
    dsm_lengths = fasta_lengths(DSM_FASTA)

    forward = load_hits(
        OUT / "NBRC_vs_DSM.tsv", nbrc_lengths, dsm_lengths
    )
    reverse = load_hits(
        OUT / "DSM_vs_NBRC.tsv", dsm_lengths, nbrc_lengths
    )

    forward_best = best_hit_per_query(forward)
    reverse_best = best_hit_per_query(reverse)

    forward_best.to_csv(
        OUT / "NBRC_best_hits.tsv", sep="\t", index=False
    )
    reverse_best.to_csv(
        OUT / "DSM_best_hits.tsv", sep="\t", index=False
    )

    # Keep only the relevant columns and give them unique names.
    forward_rbh = forward_best[
        [
            "query", "target", "pident", "alnlen",
            "qcov_pct", "tcov_pct", "evalue", "bits",
        ]
    ].rename(
        columns={
            "query": "NBRC_protein",
            "target": "DSM_protein",
            "pident": "pident_forward",
            "alnlen": "alnlen_forward",
            "qcov_pct": "NBRC_coverage_forward_pct",
            "tcov_pct": "DSM_coverage_forward_pct",
            "evalue": "evalue_forward",
            "bits": "bits_forward",
        }
    )

    reverse_rbh = reverse_best[
        [
            "query", "target", "pident", "alnlen",
            "qcov_pct", "tcov_pct", "evalue", "bits",
        ]
    ].rename(
        columns={
            "query": "DSM_protein",
            "target": "NBRC_protein",
            "pident": "pident_reverse",
            "alnlen": "alnlen_reverse",
            "qcov_pct": "DSM_coverage_reverse_pct",
            "tcov_pct": "NBRC_coverage_reverse_pct",
            "evalue": "evalue_reverse",
            "bits": "bits_reverse",
        }
    )

    rbh = forward_rbh.merge(
        reverse_rbh,
        on=["NBRC_protein", "DSM_protein"],
        how="inner",
        validate="one_to_one",
    )

    rbh.to_csv(OUT / "RBH.tsv", sep="\t", index=False)

    print(f"Proteins in NBRC FASTA: {len(nbrc_lengths)}")
    print(f"Proteins in DSM FASTA:  {len(dsm_lengths)}")
    print(f"NBRC queries with a best hit: {len(forward_best)}")
    print(f"DSM queries with a best hit:  {len(reverse_best)}")
    print(f"Reciprocal-best-hit pairs:    {len(rbh)}")
    print(f"Results saved in: {OUT}")


if __name__ == "__main__":
    main()
