#!/usr/bin/env python3

import csv
import os

def extract_accession(identifier):
    return identifier.split()[0]

def load_taxonomy(tax_file):
    """Load taxonomy file into a dictionary."""
    acc_tax = {}
    with open(tax_file, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) == 2:
                acc_tax[parts[0]] = parts[1]
    return acc_tax

def classify_pair(tax1, tax2):
    """Classify the relationship between two taxonomy strings."""
    levels = tax1.split(';')
    levels2 = tax2.split(';')
    if tax1 == tax2:
        return "SP"
    elif levels[6] == levels2[6]:
        return "GE"
    elif levels[5] == levels2[5]:
        return "FA"
    elif levels[4] == levels2[4]:
        return "OR"
    elif levels[3] == levels2[3]:
        return "CL"
    elif levels[2] == levels2[2]:
        return "PH"
    else:
        return "SU"

def process_matrix(matrix_file, tax_file, output_file):
    acc_tax = load_taxonomy(tax_file)

    with open(matrix_file, 'r', encoding='utf-8') as f:
        reader = csv.reader(f, delimiter=',')
        rows = list(reader)

    headers = [extract_accession(h) for h in rows[0][1:]]
    data = rows[1:]

    with open(output_file, 'w', encoding='utf-8') as out:
        for i, row in enumerate(data):
            row_id = extract_accession(row[0])
            for j, val in enumerate(row[1:]):
                col_id = headers[j]
                if row_id != col_id:
                    try:
                        tax1 = acc_tax[row_id]
                        tax2 = acc_tax[col_id]
                        level = classify_pair(tax1, tax2)
                        out.write(f"{level}\t{tax1}\t{row_id}\t{tax2}\t{col_id}\t{val}\n")
                    except KeyError:
                        continue  # Skip missing taxonomy entries

if __name__ == "__main__":

    markers = [
        "bylemans","delta","kelly","miya","riaz","valentini","16SarO2","evansVe",
        "kitano","mcinnes","shaw","vences","collinsmid","collinsshort","geller",
        "sauron","burgener","hanfling","minamoto","cytbmiya","miyanishida"
    ]

    for word in markers:
        matrix_file = f"sequences_{word}_curated.matrix.csv"
        tax_file = f"tax_ann_{word}.txt"
        output_file = f"{word}_pairs.dist"

        if not os.path.exists(matrix_file):
            print(f"Missing matrix file: {matrix_file}")
            continue
        if not os.path.exists(tax_file):
            print(f"Missing taxonomy file: {tax_file}")
            continue

        print(f"Processing {word}...")
        process_matrix(matrix_file, tax_file, output_file)

    print("All markers processed.")

