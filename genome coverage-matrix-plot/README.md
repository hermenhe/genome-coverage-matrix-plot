# Genome NNN coverage

Select two disjoint sets of 20-nucleotide sequences and plot their observed
5′ flanking NNN combinations. This project adapts the supplied genome-scanning
and heatmap scripts into a single command-line workflow.

## Requirements

Python 3.10 or later and the packages in requirements.txt.

```sh
python -m pip install -r requirements.txt
python find_targets.py path/to/genome.fasta --output results
```

To change the maximum number of sequences per set, add `--max-sequences 20`.
The default is 20. Use quotation marks around paths containing spaces.

## Results

- `crispr_nnn20_sets.xlsx` contains Set1_detail, Set2_detail and summary sheets.
- `Set1_matrix.csv` and `Set2_matrix.csv` contain binary coverage matrices.
- `Set1_coverage.png` and `Set2_coverage.png` show the coverage matrices.

The program prints the number of covered combinations and any missing combinations.
Empty sets produce a CSV but no figure. Results in an existing output directory
may be overwritten.

## Method and limits

Each FASTA record is scanned separately on its supplied strand using 23-base
windows. The first three bases are NNN and the remaining 20 are the candidate
sequence. Windows containing non-ACGT characters or a run of four identical
bases within the 20-mer are excluded. A greedy algorithm selects sequences
covering the most currently uncovered combinations, breaking ties by total
occurrence count and then input order. Set 2 excludes sequences selected in
Set 1. The algorithm does not guarantee the smallest possible set or coverage
of all 64 combinations. It does not scan reverse complements, circular
record boundaries, off-targets, or experimental activity. NNN coverage is
sequence coverage and does not establish nuclease PAM preference. Very large
genomes may require substantial memory. The input sequences are not included.
