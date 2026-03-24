import requests
import time
import csv

ENSEMBL_REST = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json"}

# -----------------------------
# Obtener info básica del gen
# -----------------------------
def get_gene_info(symbol):
    url = f"{ENSEMBL_REST}/lookup/symbol/homo_sapiens/{symbol}?expand=1"
    r = requests.get(url, headers=HEADERS)

    if not r.ok:
        return None

    return r.json()


# -----------------------------
# Convertir coordenadas GRCh38 → GRCh37
# -----------------------------
def liftover_to_grch37(chrom, start, end):
    region = f"{chrom}:{start}..{end}:1"

    url = f"{ENSEMBL_REST}/map/human/GRCh38/{region}/GRCh37"
    r = requests.get(url, headers=HEADERS)

    if not r.ok:
        return None

    data = r.json()

    if "mappings" not in data or len(data["mappings"]) == 0:
        return None

    mapped = data["mappings"][0]["mapped"]

    return {
        "chr": mapped["seq_region_name"],
        "start": mapped["start"],
        "end": mapped["end"]
    }


# -----------------------------
# Procesar lista de genes
# -----------------------------
def process_genes(input_file, output_file):
    results = []

    with open(input_file) as f:
        genes = [line.strip() for line in f if line.strip()]

    for gene in genes:
        print(f"Procesando {gene}...")

        info = get_gene_info(gene)

        if not info:
            print(f"  ⚠️ No encontrado")
            continue

        chrom = info.get("seq_region_name")
        start = info.get("start")
        end = info.get("end")
        strand = info.get("strand")
        gene_id = info.get("id")
        biotype = info.get("biotype")
        desc = info.get("description", "")

        # liftover
        hg19 = liftover_to_grch37(chrom, start, end)

        results.append({
            "gene_symbol": gene,
            "ensembl_id": gene_id,
            "chromosome_GRCh38": chrom,
            "start_GRCh38": start,
            "end_GRCh38": end,
            "chromosome_GRCh37": hg19["chr"] if hg19 else None,
            "start_GRCh37": hg19["start"] if hg19 else None,
            "end_GRCh37": hg19["end"] if hg19 else None,
            "strand": strand,
            "biotype": biotype,
            "description": desc
        })

        time.sleep(0.2)  # evitar rate limit

    # -----------------------------
    # Guardar CSV
    # -----------------------------
    keys = results[0].keys() if results else []

    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(results)

    print(f"\n✅ Resultados guardados en: {output_file}")


# -----------------------------
# MAIN
# -----------------------------
if __name__ == "__main__":
    process_genes("genes.txt", "genes_coordinates.csv")
    