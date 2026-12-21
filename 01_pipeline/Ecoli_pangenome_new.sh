Bash
#!/bin/bash

# stop automatically on error
set -e

# set the output directory
OUT_DIR="./Ecoli_pangenome"
mkdir -p "$OUT_DIR"

echo "[1/3] Extracting the E. coli pan-genome from the MBGD database..."
mysql -e 'SELECT g.sp,g.name, p.clustid,s.seq FROM pangenomes_20250227 p, gene g, geneseq s WHERE taxid="tax562" AND flg_rep=1 AND p.sp=g.sp AND p.name=g.name AND g.ntseq=s.id' mbgd > "$OUT_DIR/Ecoli_mbgd.fa"

echo "[2/3] Changing to the target folder and converting to FASTA..."
cd "$OUT_DIR"

# 1. Remove the header line
# 2. Add '>' at the start of each line
# 3. Replace the third space with a newline to give standard FASTA
sed '1d' Ecoli_mbgd.fa | sed 's/^/>/' | sed 's/\s/\n/3' > Ecoli_pangenome.fa

echo "[3/3] Writing the file for index building (Ecoli_pangenome_new.fa)..."
tr '\t' '&' < Ecoli_pangenome.fa > Ecoli_pangenome_new.fa

echo "Done. Files created:"
echo " - $OUT_DIR/Ecoli_pangenome.fa"
echo " - $OUT_DIR/Ecoli_pangenome_new.fa"


#build the index
salmon index -t Ecoli_pangenome_new.fa -k 31 -i   Ecoli_index