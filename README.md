# 3RAD_scripts

Support scripts for assembling paired-end 3RAD data with [Stacks 2](https://catchenlab.life.illinois.edu/stacks/), from demultiplexed reads to choosing `denovo_map.pl` parameters.

| Script | What it does |
|---|---|
| `clone-filter.sh` | Removes PCR duplicates with Stacks `clone_filter`, using the 8-nt random tag in the iTru5-8N adapter |
| `count_reads.py` | Counts reads per sample and summarizes them |
| `paris_optimize.py` | Recommends `denovo_map.pl` parameters (`m`, `M`, `n`) following Paris et al. (2017) |

## Installation

```bash
conda env create -f environment.yml
conda activate 3rad
```

`environment.yml` installs Stacks 2.68 (the version these scripts were developed with), Python, and the two packages `paris_optimize.py` uses for its plots (`matplotlib`) and spreadsheet (`openpyxl`). On a cluster, put `conda activate 3rad` in your batch script.

If Stacks is already installed, you can skip the environment. `count_reads.py` needs only Python 3.6 or later, and `paris_optimize.py` still writes its report without matplotlib and openpyxl.

## Quick Start

This starts from reads demultiplexed with `process_radtags --retain-header`, one `<sample>.1.fq.gz` and `<sample>.2.fq.gz` pair per sample in `reads/`, and a popmap. Each assembly can take hours, so on a cluster submit steps 1 and 3 as batch jobs.

```bash
conda activate 3rad

# 1. Remove PCR duplicates. This DELETES the *.rem.* files in reads/.
cd reads #read is folder with demultiplexed reads.
bash clone-filter.sh > clone-filter.log 2>&1
cd cloneFiltered
for f in *.1.1.fq.gz; do mv "$f" "${f%.1.1.fq.gz}.1.fq.gz"; done
for f in *.2.2.fq.gz; do mv "$f" "${f%.2.2.fq.gz}.2.fq.gz"; done
cd ../..

# 2. Count reads per sample
python count_reads.py -s reads/cloneFiltered -p popmap.txt -o read_counts.tsv #popmap in case there are reads you don't want to include in range and average calculation

# 3. Test assemblies: m = 3, M = n from 1 to 6, filtered to r80 loci (-R 0.8, not -r)
for i in 1 2 3 4 5 6; do
  mkdir M${i}_R80
  denovo_map.pl --samples reads/cloneFiltered --popmap popmap.txt -m 3 -M $i -n $i \
      -T 16 -o M${i}_R80 --paired -X "populations:-R 0.8"
done

# 4. Recommended m, M and n
python paris_optimize.py M*_R80 -o paris_results
```

Step 4 prints the STACKS assembly recommendation. It also lists the assemblies that Paris et al.'s n rule still needs (n = M − 1 and M + 1 at the chosen `M`). Run those the same way (for example into `M2n1_R80` and `M2n3_R80`) and repeat step 4.

---

## clone-filter.sh

Removes PCR duplicates. Read pairs with the same sequence and the same 8-nt random tag from the iTru5-8N adapter are collapsed into one pair. The tag is read from the i5 index in the FASTQ header, so run `process_radtags` with `--retain-header`. A header should end like this:

```
@LH00516:529:23N2VMLT3:2:1101:1091:1061 1:N:0:ACGTTACC+ATCTCTGC
```

The script takes no arguments. Run it from the folder that holds the `<sample>.1.fq.gz` and `<sample>.2.fq.gz` files:

```bash
bash /path/to/3RAD_scripts/clone-filter.sh > clone-filter.log 2>&1
```

For each sample it runs the command below, and the log records that sample's duplicate rate:

```bash
clone_filter -1 <sample>.1.fq.gz -2 <sample>.2.fq.gz -i gzfastq \
    -o cloneFiltered/ --null_index --oligo-len-2 8 #Assumes random oligo is on the second read and length is 8 bp.
```

- **It first deletes every `*.rem.*` file in the folder.** These are the orphan reads `process_radtags` writes. Move them elsewhere first if you want to keep them.
- Output goes to `cloneFiltered/` and is named `<sample>.1.1.fq.gz` and `<sample>.2.2.fq.gz`. Rename the files to `<sample>.1.fq.gz` and `<sample>.2.fq.gz` before running `denovo_map.pl` (the two `mv` loops in the Quick Start).
- If `cloneFiltered/` already exists or there are no `*.rem.*` files, `mkdir` or `rm` prints an error. These errors are harmless, and running the script again overwrites `cloneFiltered/`.
- Samples are filtered one at a time, so a full plate takes a while.

## count_reads.py

Counts the read pairs in each sample and writes a table and a summary. Only read 1 is counted, because read 2 always holds the same number of reads.

```bash
python count_reads.py -s reads -o read_counts.tsv                      # every <sample>.1.fq.gz
python count_reads.py -s reads -p popmap.txt -o read_counts.tsv        # only samples in the popmap
python count_reads.py -s cloneFiltered -x .1.1.fq.gz -o filtered.tsv   # clone_filter output, before renaming
```

| Option | Default | Description |
|---|---|---|
| `-s`, `--samples` | `.` | Folder with the FASTQ files |
| `-p`, `--popmap` | none | Popmap file. Only samples in column 1 are counted |
| `-t`, `--threads` | all CPUs | Number of files counted at the same time |
| `-o`, `--out` | `read_counts.tsv` | Name of the output table |
| `-x`, `--suffix` | `.1.fq.gz` | File ending of the reads to count |

Without `--popmap`, every file ending in `--suffix` is counted, except `*.rem.*` orphan files.

Output:
- `read_counts.tsv`: one row per sample, with the columns `sample` and `reads`.
- `read_counts_summary.txt`: total, mean, min, max and range, plus any samples that were missing or could not be read. The summary is also printed to the screen.

The script warns about samples with no file and about files that look truncated (the line count is not a multiple of 4). If any file cannot be read, it exits with status 1.

## paris_optimize.py

Paris et al. (2017) chose Stacks de novo parameters this way:

1. Assemble the data several times with different values.
2. Measure the same summary numbers for each assembly.
3. Choose the value where those numbers say alleles have been joined, without going further than needed.

`paris_optimize.py` does steps 2 and 3, using **only Paris et al.'s metrics and reasoning**. It works for any Stacks 2 de novo dataset, single-end or paired-end. The full guide, with background and a worked example, is in the [stacks_parameter_assessment](https://github.com/NathanWhelan/stacks_parameter_assessment) repository.

### `-R`, not `-r`

Paris et al. judge each assembly by its **r80 loci**, the loci found in at least 80% of individuals. The lowercase "r80" used by Paris et al. is confusing, because current versions of Stacks use `-R` (uppercase) to filter globally as Paris et al. did. **You should be aware of this and understand what parameters do what.**

| `populations` option | Keeps a locus if it is in | Use for this script? |
|---|---|---|
| `-R 0.8` (`--min-samples-overall`) | ≥ 80% of **all** samples | **Yes.** This is Paris's r80 |
| `-r 0.8` (`--min-samples-per-pop`) | ≥ 80% of samples **within a population** | No |

The script refuses output that was not made with `-R`. If `-r` was applied as well, it warns that both filters shaped the loci.

### Inputs

You need one assembly per parameter set, each filtered with `-R 0.8`. The simplest way is to give `denovo_map.pl` the option `-X "populations:-R 0.8"` and leave out `-r` (Quick Start, step 3). The r80 output is then written into the assembly folder itself. The other way is to run `populations -P M1 -O M1_R80 -M popmap.txt -R 0.8` on each finished assembly and pass the `_R80` folders. Use the same `populations` options for every assembly. Leave out `--paired` for single-end data.

The script reads `m`, `M` and `n` from `denovo_map.log`, so folder names don't matter. **It assumes that `denovo_map.pl` output files have not been renamed after a run.** If there is no `denovo_map.log` (Stacks programs run by hand), or the script can't find the assembly folder, describe the runs in a tab-separated table and pass it with `--runs runs.tsv`. Only `populations_dir` is required, and paths are relative to the table:

```
populations_dir	denovo_dir	m	M	n
M1_R80	asm/M1	3	1	1
M2_R80	asm/M2	3	2	2
```

### Run it

```bash
python paris_optimize.py M1_R80 M2_R80 M3_R80 M4_R80 M5_R80 M6_R80 -o paris_results
```

The screen shows the `m M n` pick, one line of reasoning for each parameter, any runs Paris's n rule still needs, and any warnings. Add `--verbose` to print the full report as well. Six runs take about 40 seconds with 8 CPUs.

### How it picks

The script groups runs into series in which only one parameter changes (`M = n`, `M`, `n` or `m`).

- **`M`** is the higher of two values:
  - the **r80 maximum**: the value with the most polymorphic r80 loci;
  - where **heterozygous loci per individual first level off** (counted from each sample's ustacks output): the first value after which the next step does not rise by more than two standard errors, paired by individual.

  If polymorphic r80 loci are still rising at the highest value tested, the pick is the level-off point. If heterozygous loci per individual rise at every step, there is no pick, and you should test higher values. On Paris et al.'s own datasets, this rule gives the values they chose (trout M5, penguin M2, earthworm M3).
- **`n`** follows Paris's n rule: the most polymorphic r80 loci among n = M − 1, M and M + 1. Until those runs exist, the report gives n = M "for now" and lists the runs to do.
- **`m`** is the r80 maximum, if you tested several values. Paris et al. chose m = 3 for all three of their datasets. Many studies use m = 3. Some use m = 5, which could be appropriate if sequencing depth is high.
- **Reported, not used to pick:** fixed SNPs in the catalog (Paris Fig. S3) and two signs of over-merging that Paris et al. name. These are SNP-dense loci, and loci with a site where ≥ 70% of samples are heterozygous (likely paralogs).

### Options

| Option | Default | What it changes |
|---|---|---|
| `-o DIR` | `paris_results` | Where the outputs go |
| `--runs FILE` | — | Read runs from a table (see Inputs) |
| `-v`, `--verbose` | off | Print the full report to the screen. `paris_report.txt` is always the full report |
| `--image png` or `--image jpeg` | off | Also save each plot page as `paris_plot_N.png` or `paris_plot_N.jpg` |
| `--plateau` | `0.01` | A step that adds fewer new polymorphic r80 loci than this share (1%) adds "very few" (Paris Fig. 4). Used only when polymorphic r80 loci are still rising at the highest value **and** heterozygous loci per individual are missing |
| `--dist-max-snps` | `6` | SNPs-per-locus plot: loci with 1 … 6 SNPs; loci with more are pooled as "7+" |
| `--tail-snps` | `10` | A locus with at least this many SNPs counts as SNP-dense |
| `--fwd-tail-snps` | scaled | Paired-end data: the SNP-dense threshold for the forward read. The default scales `--tail-snps` to the same SNP density: 10 × forward length ÷ median locus length |
| `--het-site` | `0.7` | Paris's paralog sign: a site where at least this share (70%) of all samples are heterozygous |
| `--max-snp-col` | `12` | Last SNP-count column in the spreadsheet; loci with more SNPs are pooled into the next column |
| `-t`, `--threads` | CPUs available, up to 8 | Worker processes for the fixed-SNP count. Changes only the speed |

The recommendation does not use `--tail-snps`, `--fwd-tail-snps` or `--het-site`.

### Outputs

Everything goes to the `-o` folder:
- `paris_report.txt`: the recommendation and the evidence for it. It also gives coverage per sample and lists samples below 10×, where genotyping error rises (Fountain et al. 2016).
- `paris_plots.pdf`: one page of plots for each series of runs.
- `paris_summary.xlsx`: supporting tables (per run, per tested value, per individual, SNPs per locus, fixed SNPs, coverage per sample). The `High_het_loci` sheet lists, for each run, the loci with a site where ≥ 70% of samples are heterozygous. It is ready to pass to `populations --blacklist`. In Stacks 2, `--max-obs-het` removes only the suspicious SNP, not the whole locus.

### What is not from Paris et al.

Every metric the script uses to recommend parameters is one of Paris et al.'s. These parts are the script's own:

- **The two-standard-error test, paired by individual,** for steps within individuals. Paris et al. judged their plots by eye.
- **"Began to flatten out" as a rule:** the first value after which heterozygous loci per individual don't rise beyond 2 SE. These counts include all of each individual's ustacks loci, because Paris et al. don't say whether theirs were limited to r40/r60/r80 loci.
- **The higher of the r80 maximum and the first level-off point,** when the r80 maximum lies below the level-off point. None of Paris et al.'s datasets did this. The rule extends what they did in all three (never choosing `M` below that point) to a case they did not meet. Taken alone, their r80 rule gives the r80 maximum.
- **Penguin's "relatively uniform"** read as describing polymorphism within individuals.
- **The binomial standard error** on shares of loci.
- **The thresholds:** 70% for "heterozygous in a large majority of individuals" (`--het-site`); 10 SNPs for "loci that contained many SNPs" (`--tail-snps`), scaled to the forward read (`--fwd-tail-snps`); and 1% for Fig. 4's "very few new polymorphic loci" (`--plateau`).
- **Counting SNP-dense loci in the forward read** of paired-end Stacks 2 loci. Stacks 1.42, which Paris et al. used, built loci from forward reads only.
- **The fixed-SNP count in Stacks 2:** each sample's SNPs are placed on the catalog through sstacks's CIGAR alignment, and fixed SNPs are split into no-match, between and other groups.
- **Allele collapse as the share of the tested range's change** reached by each value.
- **The `M = n` design,** which comes from the Stacks 2 protocol (Rochette & Catchen 2017). Paris et al. varied `M` with `n` held at 0 in their primary runs.

### Example: Alabama pearlshell

The data were 44 paired-end samples, assembled with m = 3 and M = n from 1 to 6, plus M2n1 and M2n3 for the n rule. Polymorphic r80 loci were highest at M1n1 and fell at every step. Heterozygous loci per individual, however, rose from M1 to M2 (in 37 of 44 individuals) and first levelled off at M2, so M = 2. The n rule picked n3, by 23 polymorphic r80 loci (0.2%) over n2. The recommendation is **m3 M2 n3**.

A sensitivity check is not part of Paris et al.'s method, but is worth doing downstream. The obvious comparisons are M2n2, since n3 wins by so little; M1n1, which the r80 rule alone gives; and M3n3. If your biological conclusions are the same, say so in your methods.

### Troubleshooting

| Message | Meaning and fix |
|---|---|
| `populations was not run with -R` | The folder was filtered with `-r`, or not filtered. Run `populations -R 0.8` on it, or reassemble with `-X "populations:-R 0.8"` and no `-r`. |
| `a per-population -r … filter was applied as well as -R …` | `denovo_map.pl` was given both `-r` and `-X "populations:-R 0.8"`. Rerun `populations` with `-R 0.8` alone. |
| `could not find the assembly for this run` | The `-P` path in `populations.log` doesn't lead to an assembly folder. Give it in a `--runs` table. |

## References

- Paris, J.R., Stevens, J.R. & Catchen, J.M. (2017) Lost in parameter space: a road map for STACKS. *Methods in Ecology and Evolution*, 8, 1360–1373. doi:10.1111/2041-210X.12775
- Rochette, N.C. & Catchen, J.M. (2017) Deriving genotypes from RAD-seq short-read data using Stacks. *Nature Protocols*, 12, 2640–2659.
- Fountain, E.D., Pauli, J.N., Reid, B.N., Palsbøll, P.J. & Peery, M.Z. (2016) Finding the right coverage: the impact of coverage and sequence quality on SNP genotyping error rates. *Molecular Ecology Resources*, 16, 966–978.

## AI Disclaimer

Claude code, using Opus models, was used to generate much of the code and README. The README was edited, heavily in some parts, by N.V. Whelan. The code was checked thoroughly by N.V. Whelan.
