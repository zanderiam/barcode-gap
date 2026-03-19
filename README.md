# barcode-gap
barcode gap visualization and filtering of aligned genetic reference sequences
After obtaining assembled references from metafishlib in .fasta format, align them using the method of choice.

1. Run the test-matrix.R on the aligned .fasta files to create distance matrices of your barcodes.
2. create a taxonomy file for you species of interest and run the accession.py script to match the format.
3. run the csv2dist.py script to convert the distance matrix to the .dist format and add the correct taxonomy.
4. run the filtertax.py script to correctly format all entries to ensure homogeneity.
5. run the 7_doNetworkstoClean.R step, which is derived and modified from https://github.com/rodriguez-ezpeleta/NEA_fish_DB to detect suspicious entries.
6. run add_speciesname.py to match entries across files for the curated sequences.
7. repeat steps 1-4 with the curated .fasta.
8. run gap_claver.R (also derived from https://github.com/rodriguez-ezpeleta/NEA_fish_DB/blob/master/6_barcodingGapGraphics.R) to visualize the barcoding gap.
