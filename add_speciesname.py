#!/usr/bin/env python3

import sys

fasta_in = sys.argv[1]
mapping_in = sys.argv[2]
fasta_out = sys.argv[3]

mapping = {}

# Build mapping dictionary
with open(mapping_in) as f:
    for line in f:
        if line.lstrip().startswith(">"):
            parts = line.lstrip()[1:].strip().split()
            acc = parts[0].split(".")[0]
            species = " ".join(parts[1:])
            mapping[acc] = species

# Rewrite FASTA
with open(fasta_in) as fin, open(fasta_out, "w") as fout:
    for line in fin:
        if line.lstrip().startswith(">"):
            acc = line.lstrip()[1:].strip().split()[0].split(".")[0]
            species = mapping.get(acc)
            fout.write(f">{acc} {species}\n")
        else:
            fout.write(line)
