#!/bin/bash

mkdir -p AMR_test VFDB_test AMR_test/summary VFDB_test/summary


# Loop through the assemblies
for asm in $(find assembly/*/contigs.fasta | head -10); do
    sample=$(basename $(dirname "$asm"))
    echo "Processing $sample"

    # Run AMR Abricate using CARD database
    abricate --db card "$asm" > AMR_test/${sample}_amr.tab

    # Run VFDB Abricate (virulence)
    abricate --db vfdb "$asm" > VFDB_test/${sample}_vfdb.tab
done

echo "Generating summary tables using"

# Create AMR summary table (presence/absence)
abricate --summary AMR_test/*.tab > AMR_test/summary/amr_summary.tsv

# Create VFDB summary table (presence/absence)
abricate --summary VFDB_test/*.tab > VFDB_test/summary/vfdb_summary.tsv

echo "Done! Summary tables created:"
echo "  - AMR (CARD): AMR_test/summary/amr_summary.tsv"
echo "  - Virulence: VFDB_test/summary/vfdb_summary.tsv"
