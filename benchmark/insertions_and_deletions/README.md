# Insertion and deletion comparison

Insertions and deletions reported by MARK and six other callers on the final alignments of 18 libraries (six Illumina and 12 nanopore with SUP v5.2), as shown in Supplementary Figure S15. Clair3 is compared on nanopore data only. Mutserve does not report insertions or deletions.

## Scripts, in the order they are run

| Script | Purpose |
|---|---|
| `run_indel_callers.sh` | Runs bcftools and LoFreq again with insertion and deletion calling switched on. LoFreq is run one position at a time. The other callers use the calls of `../scripts/run_callers.sh` |
| `collect_indels.py` | Collects every insertion and deletion and names it in rCRS notation. Different spellings of the same C-tract sequence get the same name, also when a caller writes one allele as several records |
| `read_tracts.py` | Counts the C-tract sequences in the reads of each library |
| `read_tracts_extra.py` | Counts the same way for NIST C in run 2, and counts the lengths of the tract that contains position 460 in DNA 007 |
| `score_indels.py` | Compares the calls with the expected insertions and deletions |
| `indel_table_hp.py` | Lists every call by caller, and the false calls inside and outside homopolymer regions |

Replace the paths that start with `/path/to/` with your own. The scripts read `calls/` and write to `tables/` in this folder. `collect_indels.py` also reads the Clair3 calls of the Illumina libraries. These rows were removed from the tables here.

## Tables

| File | Contents |
|---|---|
| `indel_calls.csv` | Every call, with library and allele fraction |
| `indel_score.csv` | Whether each expected insertion or deletion was found, per caller and library |
| `indel_other.csv` | Other insertions and deletions, per caller and library |
| `indel_false_positives.csv` | The 321 false calls, 294 on nanopore and 224 in homopolymer regions |
| `indel_all_by_caller.csv` | Number of libraries in which each caller reported each change. Empty means not compared |
| `read_tracts.csv` | The four most common sequences of each C-tract in every library |
| `read_tracts_nist_c_run2.csv` | The four most common sequences of the tract at 303–315 in the three NIST C libraries of run 2, which are not among the 18 libraries. The expected sequence is on 28–29% of the reads |
| `read_tracts_460_lengths.csv` | Lengths of the tract at 456–463 in the DNA 007 nanopore reads. The correct length is 8, and 72–79% of the reads gave another length |
