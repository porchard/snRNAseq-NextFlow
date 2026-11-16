# NextFlow pipeline for 10X snRNA-seq data

## Dependencies
Singularity (v. 4) and NextFlow (>= v. 20.10.1). Containers with the software for each step are pulled from Docker Hub (`docker://` URIs in `main.nf`). The CellBender step requires a GPU.

## Configuration
Paths to reference files must be included in the `nextflow.config` file -- check that file and change paths accordingly. Each is given per genome (currently `hg38` and `mm10`), and the genome names used in the library config (see below) must match these keys. These include:

1. STAR indices (compatible with STAR v. 2.7.10a)
2. GTF files
3. Chrom size files

`nextflow.config` also contains cluster-specific settings that you may need to change for your environment:

* The executor (`slurm`) and Slurm account (`--account=scjp0`)
* The Singularity bind mounts (`/scratch`, `/nfs`, `/gpfs`)
* The GPU partition and resources used for the `cellbender` process (`--partition=gpu_mig40 --gres=gpu:1`)
* Optionally, a Singularity cache directory (`singularity.cacheDir`), to avoid re-downloading containers

When launching the pipeline, as shown in the `nextflow` command below, you'll also need to set the following:

1. The location of the results directory (e.g., `--results /path/to/results`)
2. The 10x Chromium chemistry version ('V2', 'V3', 'GEX5', or 'multiome'; e.g., `--chemistry multiome`). Note for 5' GEX ('GEX5'), read 1 is currently assumed to include cDNA in addition to the CB, UMI, and adapter; i.e. its length should be > 39 bp.
3. The location of the barcode whitelist (e.g., `--barcode-whitelist /path/to/737K-arc-v1.txt`). The whitelists are within this directory but must be unzipped before use. For Chromium 3' GEX v3, this is the 3M-february-2018.txt.gz file; for 3' GEX v2 or 5' GEX v1 and v2, this is the 737K-august-2016.txt.gz file; for multiome, this is 737K-arc-v1.txt.gz)

Lastly, you'll need to include information about each RNA-seq library, including the genome(s) to which it should be mapped, and the paths to the fastq files for each readgroup. Organize this information in a JSON file, as in library-config.json. For each readgroup, the '1' fastq file corresponds to the sequencing read including the UMI and the nucleus index (and, for 5' GEX, some cDNA); the '2' fastq file refers to the sequencing read representing only cDNA. The 'genome' attribute is given as a list; if more than one genome is listed, the library is mapped to each genome separately.

## Running
Once you have all of the above information, you can run the pipeline as follows (in this case, indicating the path to the results on the command line):

```bash
nextflow run -resume -params-file library-config.json --barcode-whitelist /path/to/barcode-whitelist.txt --chemistry multiome --results /path/to/results /path/to/main.nf
```

## Output
Output files are generally named `{library}-{genome}.*`.

* `barcode-whitelist-matching/whitelist-matching.png`: Per-library summary of how well read barcodes match the barcode whitelist. It shows total and primary alignments, and the fraction of primary alignments where the raw barcode (CR) is on the whitelist, the corrected barcode (CB) is on the whitelist, and CR == CB.
* `bigwig/*`: Stranded (separate `.fwd.bw` and `.rev.bw`) RNA-seq coverage files, scaled per million reads
* `cellbender/learning-rate-{learning_rate}/*`: CellBender results. CellBender is run with two learning rates (0.0001 and 0.00001) and with FPR values of 0.01, 0.05, and 0.1
* `emptyDrops/cellbender-learning-rate-{learning_rate}/*`: emptyDrops results (`*.knee.txt` and `*.pass.txt`), using the CellBender metrics from the corresponding learning rate
* `fastqc/*`: fastqc results for each fastq file
* `interactive-barcode-rank-plots/*`: Interactive (HTML) barcode rank plots
* `multiqc/fastq/*`: multiqc summaries of fastqc results
* `multiqc/star/*`: multiqc summaries of STAR logs
* `prune/*`: filtered bam files (uniquely mapped primary alignments only; duplicates NOT removed)
* `qc/*`: Per-barcode QC metrics (`*.qc.txt`), QC metric plots (`*.metrics.png`), and suggested QC thresholds (`*.suggested-thresholds.tsv`)
* `starsolo/*`: starsolo output. Count matrices derived using a variety of counting methods (see STAR manual) are in `starsolo/{library}-{genome}/{library}-{genome}.Solo.out/*`
