import sys
from Bio import SeqIO

# Check for correct number of arguments
if len(sys.argv) != 4:
    print("Usage: python3 script.py <fasta_file> <taxonomy_file> <output_file>")
    sys.exit(1)

# Assign command-line arguments to variables
fasta_file = sys.argv[1]
taxonomy_file = sys.argv[2]
output_taxonomy_file = sys.argv[3]

# Step 1: Parse the FASTA file and build a mapping from species name to accession numbers
species_to_accessions = {}
for record in SeqIO.parse(fasta_file, "fasta"):
    accession = record.id
    species_name = ' '.join(record.description.split()[1:3])  # Extract species name
    species_to_accessions.setdefault(species_name, []).append(accession)

# Step 2: Read the taxonomy file and build the output lines
expanded_taxonomy_lines = []
with open(taxonomy_file, 'r') as tax_file:
    for line in tax_file:
        parts = line.strip().split('\t')
        species_name = ' '.join(parts[0].split()[:2])
        taxonomy_info = '\t'.join(parts[1:])
        if species_name in species_to_accessions:
            for accession in species_to_accessions[species_name]:
                expanded_taxonomy_lines.append(f"{accession}\t{taxonomy_info}\n")

# Step 3: Write the output to a new file
with open(output_taxonomy_file, 'w') as out_file:
    out_file.writelines(expanded_taxonomy_lines)

print(f"Expanded taxonomy file created: {output_taxonomy_file}")
