# Pogonus chalceus population genomics pipeline

November 2026 workflow, KU Leuven WICE HPC. Reference: `Pchalceus_LW_final.fasta`; 123 samples, CHR1–CHR11.

## Setup

Place the main shell scripts and `merge_allsites_v2.py` in `$BASE/scripts/`, and `popgenWindows_egglib.py` in `$BASE/` alongside `genomics.py`, `parseVCF.py` and `popfile.txt`. The latter three files were not included in the supplied script dump; recover the exact versions used for the analysis. Retain upstream authorship and licenses. Supply the reference FASTA, BWA indexes and FASTA `.fai`, and paired FASTQs in `reads/`. Review hard-coded HPC paths, account, modules, sample IDs and conda environments before running. The original scripts use `variant_tools`, base Python with EggLib/NumPy, and `pixy` (2.2.6), as well as BWA, SAMtools, Picard, BCFtools 1.12, Java, pysam and Beagle `27Feb25.75f`.

## Execution order

Run from the popgen base directory. Wait for successful completion of each array before submitting the next stage.

```bash
mkdir -p scripts/logs
sbatch scripts/01_map.sh
# After mapping:
sbatch scripts/02_fix.sh
# After BAM validation:
sbatch scripts/03_call.sh
# After calling/phasing:
sbatch scripts/05_build_allsites.sh
# After merging:
sbatch scripts/07_validate.sh
# After validation:
sbatch scripts/06_convert_allsites.sh
# After conversion:
sbatch scripts/08_stats.sh
sbatch scripts/10_stats_pixy.sh
```

The Python merge helper is invoked by 05; the EggLib Python script is invoked by 08. Do not submit them independently. Pixy uses VCFs, not calls files.

## Datasets

- `snp_only`: phased SNP calls with original missingness restored.
- `allsites_noimpute`: those same phased SNP genotypes plus depth-filtered invariant positions.
- `allsites_imputed`: Beagle SNP genotypes before missingness restoration plus the same invariant positions. Beagle `impute=false` does not prevent filling missing genotypes at input markers. Invariant sites are not imputed.

## Statistics

25 kb windows, 12.5 kb step. EggLib maximum missingness 0.5, minimum input sites 250. EggLib produces both genomics.py and EggLib estimators; verify units and effective-site normalization before plotting. Pixy calculates pi, dxy, fst, tajima_d and watterson_theta with WC FST and component output. The three retained pairs are Belgium (pop0), France (pop1), Spain Barbate (pop4). EggLib: 99 tasks; Pixy: 66 tasks.

## Changes from supplied scripts

- `03_call.sh` uses the supplied corrected `call_snps_chr7_11_fixed.sh` implementation, with array extended to 1–11 and generic job/log name. This is a unified rerun script, not a claim that every historical chromosome used that exact version.
- `05_build_allsites.sh`: added explicit array 1–11, concurrency 3.
- `08_stats.sh`: narrowed the supplied five-pair array to three pairs, retaining original population IDs and the supplied 0.5 missingness threshold. The original 165-job script is archived.
- `10_stats_pixy.sh`: enforce version 2.2.6, rather than only printing it.
- Other main scripts preserved from the supplied dump. Original files are archived separately, including superseded and recovery scripts; do not run the archive as a pipeline.

## Limitations

Main shell scripts passed `bash -n`; main Python files passed AST parsing. No HPC execution or numerical validation was performed here. The embedded Python helper and external tool behavior require the actual HPC environment. The original EggLib code is preserved; review its handling of missing data, diploid structure for FstWC, and Pi normalization before publication. EggLib and Pixy missing-data rules and window coordinates may differ. The exact upstream dependency revisions, metadata, and software environment versions were not supplied. Historical 25% missingness results are distinct from the 50% rerun.
