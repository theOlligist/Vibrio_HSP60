#!/usr/bin/env bash
# Usage: bash hsp60_TaxandTree.sh input.fasta ./FormattedBlastDatabase DB_metadata.csv outgroup_fasta_sequence OutputDirectory
# Keep blast_select.py and VisualizeTree.R in the same directory as this shell script.
# Run in an environment with Python/Biopython, BLAST+, MAFFT, and R (ggplot2, ggtree, ape) available.
set -euo pipefail  # Stop on errors, unset variables, and failures within pipelines.

if [[ $# -lt 5 || $# -gt 6 ]]; then
    echo 'Usage: bash run_hsp60.sh INPUT_FASTA DB_PREFIX TAXONOMY_CSV OUTGROUP_FASTA NEW_OUTDIR [IQTREE_ENV]' >&2
    exit 2
fi

# $1 ... $5 are positional arguments. Quote paths so spaces do not split them.
input=$1
database=$2
taxonomy=$3
outgroup=$4              # A different outgroup FASTA can be supplied for each run.
outdir=$5
iqtree_env=${6:-phylogeny}  # Optional sixth argument; default environment name.
threads=4                 # Change CPU usage here if desired.
seed=42                   # Makes random hit sampling and IQ-TREE reproducible.
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

# Check files and executables before doing expensive work.
[[ -f $input && -s $input ]] || { echo "Missing/empty FASTA: $input" >&2; exit 1; }
[[ -f $taxonomy && -s $taxonomy ]] || { echo "Missing/empty CSV: $taxonomy" >&2; exit 1; }
[[ -f $outgroup && -s $outgroup ]] || { echo "Missing/empty outgroup FASTA: $outgroup" >&2; exit 1; }
[[ ! -e $outdir ]] || { echo "Use a new output directory: $outdir" >&2; exit 1; }
for tool in python3 blastn blastdbcmd mafft conda Rscript; do
    command -v "$tool" >/dev/null || { echo "Not found on PATH: $tool" >&2; exit 1; }
done
python3 -c 'import Bio' || {
    echo 'Install Biopython for the current Python: python3 -m pip install biopython' >&2
    exit 1
}

# 1. Python validates input formats, searches local cpnDB, selects references,
#    attaches taxonomy, and removes exact duplicate sequences.
#    The database argument is the prefix from makeblastdb -out, not the FASTA.
python3 "$script_dir/blast_select.py" "$input" \
    --db "$database" --taxonomy "$taxonomy" --outdir "$outdir" \
    --threads "$threads" --seed "$seed" --outgroup "$outgroup"

dereplicated="$outdir/TreeSequences_dereplicated.fasta"
aligned="$outdir/TreeSequences_aligned.fasta"
prefix="$outdir/hsp60_tree"
[[ -s $dereplicated ]] || { echo 'Dereplicated FASTA missing or empty.' >&2; exit 1; }

# At least four sequences are required for this branch-supported tree workflow.
# Count > header lines, not sequence lines (FASTA sequences may wrap).
sequence_count=$(awk '/^>/{n++} END{print n+0}' "$dereplicated")
[[ $sequence_count -ge 4 ]] || { echo 'Need at least four distinct sequences.' >&2; exit 1; }

# 2. MAFFT writes the alignment to stdout and progress/errors to stderr.
#    Keep them in separate files. Publish the final alignment only on success.
mafft --version > "$outdir/software_versions.txt" 2>&1
blastn -version >> "$outdir/software_versions.txt" 2>&1
python3 --version >> "$outdir/software_versions.txt" 2>&1
mafft --thread "$threads" --auto "$dereplicated" \
    > "$aligned.tmp" 2> "$outdir/mafft.log"
[[ -s $aligned.tmp ]] || { echo 'MAFFT produced no alignment.' >&2; exit 1; }
mv "$aligned.tmp" "$aligned"
echo 'MAFFT: completed successfully' >> "$outdir/Seqtracking.txt"

# 3. Enable Conda in this non-interactive shell, then activate the IQ-TREE env.
#    A child shell does not necessarily inherit your interactive conda function.
conda_base=$(conda info --base)
source "$conda_base/etc/profile.d/conda.sh"
conda activate "$iqtree_env"

# Package versions use different executable names; choose the first available.
iqtree_bin=''
for candidate in iqtree3 iqtree2 iqtree; do
    if command -v "$candidate" >/dev/null; then iqtree_bin=$candidate; break; fi
done
[[ -n $iqtree_bin ]] || { echo "IQ-TREE not found after activating $iqtree_env" >&2; exit 1; }
"$iqtree_bin" --version >> "$outdir/software_versions.txt" 2>&1

# ModelFinder selects a model. The two 1,000-replicate tests estimate support.
# DNA specifies nucleotide data; --prefix names the resulting files.
"$iqtree_bin" -s "$aligned" -st DNA -m MFP \
    -B 1000 --alrt 1000 -T "$threads" -seed "$seed" --prefix "$prefix"
[[ -s $prefix.treefile ]] || { echo 'IQ-TREE did not produce a tree file.' >&2; exit 1; }
printf 'IQ-TREE: completed successfully\nTree file: %s.treefile\n' "$prefix" >> "$outdir/Seqtracking.txt"
# 4. Restore the original environment and save the tree as a PDF.
conda deactivate
tree_name=$(basename -- "$input")
tree_name=${tree_name%.fasta}
Rscript "$script_dir/VisualizeTree.R" "$prefix.treefile" "$tree_name"
printf 'Visualization: completed successfully\nPDF: %s.pdf\n' "$tree_name" >> "$outdir/Seqtracking.txt"
printf '\nFinished. Tree PDF: %s.pdf\n' "$tree_name"
