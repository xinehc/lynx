# Lynx
Lynx: lightweight profiling of antibiotic resistance genes from short-read metagenomes

## Quick start
### Installation

<a href="https://anaconda.org/xinehc/lynx"> <img src="https://anaconda.org/xinehc/lynx/badges/version.svg" /> </a>
<a href="https://anaconda.org/xinehc/lynx"> <img src="https://anaconda.org/xinehc/lynx/badges/latest_release_date.svg" /> </a>

```bash
conda install -c bioconda -c conda-forge diamond pigz wget xinehc::lynx
```

### Database setup
Download the latest database from [Zenodo](https://doi.org/10.5281/zenodo.17536666):
```bash
curl -sL 'https://zenodo.org/api/records/17536666/versions/latest' \
  | tee >(grep -oE '"version" *: *"[^"]+"' | cut -d'"' -f4 | xargs -I{} echo 'Downloading database ver. {} ...' >&2) \
  | grep -oE 'records/[0-9]+/files/db\.fa' | xargs -I{} wget -qN --show-progress 'https://zenodo.org/{}'
```

### Run Lynx
Download an [example dataset](https://zenodo.org/records/15681353) containing 1,000,000 paired-end short reads:
```bash
wget -qN --show-progress 'https://zenodo.org/records/15681353/files/example.tar.gz'
tar -xvf example.tar.gz
```

> [!TIP]
> If you have single-end reads, use `--single`; otherwise files with suffixes `<_(1|2)>`, `<_(R1|R2)>`, or `<_(fwd|rev)>` will be merged. Use `--level type` for totals by ARG type, `--level subtype` (default) for totals by ARG subtype, or `--level sequence` for a row per reference sequence. You can change levels using the same output folder to reuse the caches `<*.out.gz>`.


Run Lynx:
```bash
lynx -d db.fa -o . example/*.fasta
```

The `output.genome.tsv` file contains estimated genome copies obtained by mapping reads to eight bacterial/archaeal marker genes:

```text
sample  genome
sample  61.96256249999998
```

The `output.abundance.tsv` file contains estimated ARG copies and the associated abundances in copies per genome (i.e., ARG copies divided by genome copies):
```text
sample  type          subtype  copy                abundance
...
sample  sulfonamide   sul2     169.6515000000011   2.737967784983088
sample  sulfonamide   sul3     26.407499999999985  0.426184762775103
sample  tetracycline  tet(A)   163.34649999999962  2.636212793814001
sample  tetracycline  tet(D)   14.866000000000014  0.2399190640316081
sample  tetracycline  tet(L)   7.928500000000006   0.12795629619094606
...
```
