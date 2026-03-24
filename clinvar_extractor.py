#!/usr/bin/env python3

import requests
import time
import xml.etree.ElementTree as ET
import argparse
import pandas as pd

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DEFAULT_RETMAX = 500 # maximum number of records to retrieve
DEFAULT_BATCH_SIZE = 50 # number of records to fetch in each batch
DEFAULT_DELAY_TIME = 2 # seconds

def search_clinvar(term, retmax=DEFAULT_RETMAX):
    url = BASE_URL + "esearch.fcgi"
    params = {
        "db": "clinvar",
        "term": term,
        "retmax": retmax
    }
    r = requests.get(url, params=params)
    root = ET.fromstring(r.text)
    
    ids = [id_elem.text for id_elem in root.findall(".//Id")]
    return ids

def fetch_details(ids):
    url = BASE_URL + "esummary.fcgi"
    params = {
        "db": "clinvar",
        "id": ",".join(ids)
    }
    r = requests.get(url, params=params)
    return r.json()

def extract_snps(data):
    snps = []
    
    for uid, record in data['result'].items():
        if uid == 'uids':
            continue
        
        title = record.get("title", "")
        
        # Filtrar por SNP (rs)
        if "rs" in title:
            snps.append({
                "clinvar_id": uid,
                "title": title,
                "gene": record.get("gene_sort", "NA"),
                "clinical_significance": record.get("clinical_significance", "NA")
            })
    
    return snps

def process_clinvar_data(trait, variant_type, retmax, batch_size, delay):
        query = f"{trait}[trait] AND {variant_type}"
        
        print(f"Searching: {query}")
        ids = search_clinvar(query, retmax=retmax)
        
        print(f"✅ Found: {len(ids)} records")
        
        all_snps = []
        
        # Process in batches
        for i in range(0, len(ids), batch_size):
            batch = ids[i:i+batch_size]
            data = fetch_details(batch)
            snps = extract_snps(data)
            all_snps.extend(snps)
            
            time.sleep(delay)  # avoid rate limit

        # Create a dataframe and save results
        header = ["clinvar_id", "title", "gene", "clinical_significance"]
        df = pd.DataFrame(all_snps, columns=header)
        
        return df, all_snps

def main():
    parser = argparse.ArgumentParser(description="Extract SNPs from ClinVar for a given trait.")
    parser.add_argument("--trait", type=str, default="breast cancer", help="Trait to search for")
    parser.add_argument("--variant_type", type=str, default="single nucleotide variant", help="Type of variant to filter")
    parser.add_argument("--retmax", type=int, default=DEFAULT_RETMAX, help="Maximum number of records to retrieve")
    parser.add_argument("--output", type=str, default="clinvar_snps.tsv", help="Output file name")
    parser.add_argument("--batch_size", type=int, default=DEFAULT_BATCH_SIZE, help="Number of records to fetch in each batch")
    parser.add_argument("--delay", type=float, default=DEFAULT_DELAY_TIME, help="Delay between API requests to avoid rate limits")
    args = parser.parse_args()
    # Call processing function
    df, all_snps = process_clinvar_data(args.trait, args.variant_type, args.retmax, args.batch_size, args.delay)
    # Save results
    df.to_csv(args.output, sep="\t", index=False)
    
    print(f"💾 SNPs guardados: {len(all_snps)}")

if __name__ == "__main__":
    main()