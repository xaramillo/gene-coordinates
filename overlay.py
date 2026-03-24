import pandas as pd
from intervaltree import IntervalTree

genes = pd.read_csv("genes_coordinates.csv")
manifest = pd.read_csv("manifest.csv")

manifest = manifest.dropna(subset=["Chr", "MapInfo"])

trees = {}

# construir árboles por cromosoma
for _, row in genes.iterrows():
    print(f"Procesando {row['gene_symbol']}...")
    chrom = str(row["chromosome_GRCh37"])
    start = int(row["start_GRCh37"])
    end = int(row["end_GRCh37"])
    gene = row["gene_symbol"]

    if chrom not in trees:
        trees[chrom] = IntervalTree()

    trees[chrom].addi(start, end + 1, gene)

results = []

for _, snp in manifest.iterrows():
    chrom = str(snp["Chr"])
    pos = int(snp["MapInfo"])
    snp_name = snp["Name"]

    if chrom in trees:
        hits = trees[chrom][pos]

        if hits:
            for hit in hits:
                results.append({
                    "gene": hit.data,
                    "snp": snp_name,
                    "chr": chrom,
                    "position": pos
                })
        else:
            results.append({
                "gene": "NA",
                "snp": snp_name,
                "chr": chrom,
                "position": pos
            })
    else:
        results.append({
            "gene": "NA",
            "snp": snp_name,
            "chr": chrom,
            "position": pos
        })

results_df = pd.DataFrame(results).loc[lambda df: df["gene"] != "NA"].sort_values(by=["gene", "chr", "position"])
results_df = results_df.drop_duplicates(subset=["chr", "position"], keep="first")
results_df.to_csv("gene_snp_overlap.csv", index=False)