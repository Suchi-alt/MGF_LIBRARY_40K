# MGF Library 40K — Live Sequencing Dashboard

Real-time construct library completeness monitoring for Oxford Nanopore sequencing runs. Maps FASTQ chunks to the MGF reference library as they come off the sequencer and reports per-construct coverage and identity across four sub-libraries (Lib1–Lib4) after every chunk.

Works with any ONT kit — ligation (LSK), rapid (RAD), amplicon, or native DNA.

---

## How It Works

Two scripts, run in order:

### 1. `monitor_35k_episteme.sh`

This is the entry point. Run this and leave it running for the duration of the sequencing run.

It does the following:
- Watches `BASE_MINKNOW_DIR` for a new run folder to appear (polls every 5 seconds)
- Once the run directory and `fastq_pass` folder exist, it locks on
- Processes all **existing** FASTQ / FASTQ.GZ files first (useful if the run has already started)
- Skips files it has already processed (safe to restart mid-run)
- For each new FASTQ chunk: copies it locally, maps it with `minimap2`, converts to BAM with `samtools`, calls the Python dashboard, then deletes the BAM
- After the backlog is cleared, switches to **live monitoring** with `inotifywait` — picks up every new chunk the moment MinKNOW writes it

```bash
bash monitor_35k_episteme.sh
```

### 2. `live_dashboard_35k_lsk.py`

Called automatically by the shell script after each chunk is mapped. You do not run this directly unless you have a BAM file you want to process manually.

It does the following:
- Reads the BAM file and filters out unmapped, secondary, supplementary, and duplicate reads
- Discards any read with less than 50% reference coverage
- For each passing read, calculates reference coverage and sequence identity (from the NM tag)
- Accumulates per-construct statistics (read count, cumulative coverage, cumulative identity) into `state_35k.json`
- Classifies each construct into quality tiers (see below)
- Renders the terminal dashboard
- Writes / overwrites `live_report.csv`

If you do need to run it manually:
```bash
python live_dashboard_35k_lsk.py <bam_file> <barcode_id>
```

---

## Configuration

Both files have a configuration block at the top. Edit these before starting a run.

### `monitor_35k_episteme.sh`

```bash
BASE_MINKNOW_DIR="/var/lib/minknow/data/PNP68_PNP69/PNP69"
```

Change this to match the MinKNOW data path on your sequencing machine.

### `live_dashboard_35k_lsk.py`

```python
BARCODE_MAP = {
    "barcode07": "Lib1_JAY",
    "barcode08": "Lib2_JAY",
    "barcode09": "Lib3_JAY",
    "barcode10": "Lib4_JAY",
}
```

Maps ONT barcode folder names (as written by MinKNOW) to sample labels. Check the `fastq_pass` directory to confirm the exact folder names for your kit before starting.

```python
EXPECTED_CONTENT = {
    "Lib1_JAY": ["Lib1"],
    "Lib2_JAY": ["Lib2"],
    "Lib3_JAY": ["Lib3"],
    "Lib4_JAY": ["Lib4"],
}
```

Defines which sub-library is expected in each sample. If reads from an unexpected sub-library exceed 1% of total reads for a sample, the dashboard prints a warning.

---

## Reference Files

The pipeline maps against `all_constructs_trimmed.mmi` — a combined minimap2 index of all four sub-libraries. This must be in the working directory before running.

To rebuild the index from the FASTA:
```bash
minimap2 -d all_constructs_trimmed.mmi all_constructs_trimmed.fa
```

Individual library references (`Lib1_trimmed.fa`, `Lib2_trimmed.fa`, etc.) and barcode references are included in the repo for reference but are not used by the main pipeline.

---

## Output

### Terminal dashboard

Refreshes after every chunk. Shows per-sample, per-library construct counts at each quality tier, plus diversity stats (mean and median reads per construct).

```
====================================================================================================
 MGF 35K LIVE DASHBOARD | Latest Chunk: barcode07 | Report Saved: live_report.csv
====================================================================================================

 SAMPLE: Lib1_JAY (Reads: 12543)
 Tier            | Lib1           | Lib2           | Lib3           | Lib4
 90/95 (Strict)  | 842/900 (93%) | 0/900  (0%)   | 0/900  (0%)   | 0/900  (0%)
 90/90 (Good)    | 878/900 (97%) | 0/900  (0%)   | 0/900  (0%)   | 0/900  (0%)
 80/90 (Okay)    | 891/900 (99%) | 0/900  (0%)   | 0/900  (0%)   | 0/900  (0%)
    Diversity: Lib1: µ=14 med=12
```

### `live_report.csv`

Written after every chunk. One row per construct that passes the minimum threshold (>90% coverage, >90% identity).

| Column | Description |
|--------|-------------|
| Sample | Sample label from BARCODE_MAP |
| Library | Sub-library (Lib1–Lib4) parsed from FASTA header |
| Gene_ID | Construct reference name |
| Valid_Reads | Reads passing all filters for this construct |
| Avg_Cov | Mean reference coverage (%) |
| Avg_ID | Mean sequence identity (%) |
| Status | `STRICT_PASS` (>95% ID) or `GOOD_PASS` (>90% ID) |

### `state_35k.json`

Cumulative per-construct statistics written after every chunk. Allows the pipeline to be stopped and restarted without losing data — already-processed FASTQs are skipped automatically.

---

## Quality Tiers

| Tier | Min Coverage | Min Identity |
|------|-------------|-------------|
| 90/95 Strict | >90% | >95% |
| 90/90 Good | >90% | >90% |
| 80/90 Okay | >80% | >90% |
| Excluded | <80% or failing filters | — |

Only reads with ≥50% reference coverage reach tier classification. Unmapped, secondary, supplementary, and within-chunk duplicate reads are excluded before any classification.

---

## Dependencies

```bash
pip install pysam numpy
sudo apt-get install minimap2 samtools inotify-tools
```

| Tool | Purpose |
|------|---------|
| minimap2 | ONT-mode alignment (`map-ont`, `--secondary=no`) |
| samtools | SAM to BAM conversion |
| pysam | BAM parsing in Python |
| numpy | Mean / median read statistics |
| inotifywait | Live file-system watching (Linux only) |

---

## Directory Structure During a Run

```
mgf_analysis/
├── all_constructs_trimmed.fa       # Combined reference FASTA
├── all_constructs_trimmed.mmi      # minimap2 index (required)
├── Lib1_trimmed.fa / .mmi          # Individual library references
├── Lib2_trimmed.fa / .mmi
├── Lib3_trimmed.fa / .mmi
├── Lib4_trimmed.fa / .mmi
├── Lib1_barcode.fa / .mmi          # Barcode references
├── barcodes_mgf40k.fa / .mmi
├── live_dashboard_35k_lsk.py
├── monitor_35k_episteme.sh
├── state_35k.json                  # Auto-generated, cumulative
├── live_report.csv                 # Auto-generated, updated each chunk
├── 01_reads/                       # Local copies of processed FASTQs
└── 02_mapping_chunks/              # Temporary BAMs (deleted after processing)
```

---

## Restartability

If the run is interrupted, re-run `bash monitor_35k_episteme.sh`. It will skip all FASTQs already in `01_reads/` and pick up from where it left off. `state_35k.json` retains all previously accumulated data. To start completely fresh, delete `state_35k.json` and `01_reads/`.
