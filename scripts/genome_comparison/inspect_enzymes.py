import pandas as pd

d = pd.read_csv("results/genome_comparison/mmseqs/gene_categories.tsv", sep="\t")
u = d[(d.categoria == "unico") & (d.replicon.isin(["CP035094.1", "CP001982.1"]))]

kw = "dehydrogenase|kinase|synthase|synthetase|transferase|reductase|isomerase|transporter|permease"
m = u[u["product"].str.contains(kw, case=False, na=False)]

print(m.groupby("cepa").size())
print()
print(m[["cepa", "locus_tag", "product"]].to_string())

m.to_csv("results/genome_comparison/mmseqs/unique_enzyme_like.tsv", sep="\t", index=False)
