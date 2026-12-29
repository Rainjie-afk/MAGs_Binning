# Metagenome-assembled genome utilities

[binning.py](binning.py) is the standalone entry point. It needs Python 3.10 or
newer and uses the standard library. On Windows use `py -3`. On Linux and macOS
use `python3`. Each invocation runs one command.

```powershell
py -3 binning.py --help
py -3 binning.py extract --help
py -3 binning.py checkm CGJMetagenome_checkm7010.tsv selected.txt --list-only
```

The last example uses the already filtered table in this directory. It writes
one filename per line. Local commands create new outputs and refuse to
overwrite existing files. Choose a fresh destination for each run. If a batch
stops, earlier successful outputs remain. Keep output folders outside input trees.

## Command guide

| Command | Input and result |
| --- | --- |
| `download` | A list of ENA `fasp.sra.ebi.ac.uk:/...` paths. Uses Aspera when available, then HTTPS. Skips nonempty existing files. Use `verify` to check them. |
| `stats` | Versioned GCF or GCA accessions, or a file via `-i`. Queries NCBI and writes CSV or TSV. |
| `verify` | A folder of compressed reads and matching .md5 files, or an ENA TSV via `--report`. Returns a nonzero status for missing or mismatched files. |
| `reads` | Copies compressed read files with _R1 and _R2 changed to _1 and _2. |
| `metawrap` | Copies bin.*.fa files using the sample, binner and bin number in each name. |
| `map` | Converts one folder of .fa bins to a two-column contig-to-bin TSV. |
| `prefix` | Adds the sample to filenames and k-number FASTA headers. Use `--by-file` to keep filenames and prefix every header with its file stem. |
| `checkm` | Keeps rows with completeness ≥70 and contamination ≤10 by default. Writes TSV or a filename list. |
| `collect` | Copies the files named by `--names`, or recursively gathers .fa files with unique names. |
| `dedup` | Keeps the first occurrence of each trimmed text line. Use `--uniprot` for UniProt header lists. |
| `hits` | Joins 12-column BLAST tables to *_headNames.tsv files and optional taxonomy. Writes all hits, selected hits and unique bin/sequence pairs for selected bins. |
| `extract` | Extracts exact FASTA IDs from a list or table. Directory mode uses ID for the file stem and Seq_ID for the record. |
| `tpm` | Reads one idxstats file or a folder of *_TPM and *_TPM.tsv files. Preserves the original *_TMP.tsv output suffix. |
| `reference` | Lists, displays or saves the embedded site-specific scripts and notes. |

## Examples with your own files

```powershell
py -3 binning.py collect draft_bins selected_bins --names selected.txt
py -3 binning.py extract proteins.faa selected.faa --ids targets.tsv
py -3 binning.py hits blast_tables reports --heads reference_headers
py -3 binning.py extract nucleotide_bins selected.fna --ids reports/AllBins_ILA_LAA_SeqID.csv
py -3 binning.py tpm counts results
```

For `hits`, put one TSV per bin in the input folder. The filename stem,
after removing the optional _ILA_LA_prot_result suffix, must match the FASTA
file stem. The default required labels are fldI, FldB_FldC and fldH.
The output keeps distinct bin/sequence pairs even when bins share a sequence
ID. This replaces the manual exclusions and repeated rows in the original R
analysis. Use `reference blast-r` to inspect that analysis.

## Cluster jobs and project notes

```powershell
py -3 binning.py reference
py -3 binning.py reference assembly
py -3 binning.py reference das-job --save local-das.job
```

The embedded references retain the original paths, comments and project
settings. Some mix shell, R, Python and manual instructions. Review paths,
dependencies and file operations before reusing individual sections. The
toolkit does not execute these excerpts or submit jobs. The original files
and the dated GitHub snapshot remain available for comparison.
