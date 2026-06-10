import sys
import pysam
import json
import os
import re
import csv
import numpy as np
from collections import defaultdict

# ==============================================================================
#                               CONFIGURATION
# ==============================================================================
STATE_FILE = "state_35k.json"
REPORT_FILE = "live_report.csv"
REF_FASTA = "all_constructs_trimmed.fa"

# --- CONFIGURATION ---
BARCODE_MAP = {
    "barcode07": "Lib1_JAY",
    "barcode08": "Lib2_JAY",
    "barcode09": "Lib3_JAY",
    "barcode10": "Lib4_JAY",
}

EXPECTED_CONTENT = {
    #"Lib1_8_phu": ["Lib1"],
   "Lib1_JAY": ["Lib1"],
   "Lib2_JAY": ["Lib2"],
   "Lib3_JAY": ["Lib3"],
   "Lib4_JAY": ["Lib4"],  
}

# ==============================================================================
LIB_PATTERN = re.compile(r"(Lib\d+)", re.IGNORECASE)
REF_META = {}
LIB_TOTALS = defaultdict(int)


def load_reference_metadata():
    if not os.path.exists(REF_FASTA):
        print(f"Error: {REF_FASTA} not found.")
        sys.exit(1)

    with open(REF_FASTA, 'r') as f:
        for line in f:
            if line.startswith(">"):
                header = line.strip()[1:]
                gene_id = header.split()[0]

                match = LIB_PATTERN.search(header)
                lib_tag = match.group(1) if match else "Unknown"

                REF_META[gene_id] = lib_tag
                LIB_TOTALS[lib_tag] += 1


# ==============================================================================
#                               MAIN UPDATE
# ==============================================================================
def update_dashboard(new_bam_file, barcode_id):

    # Load State
    if os.path.exists(STATE_FILE):
        with open(STATE_FILE, 'r') as f:
            db = json.load(f)
    else:
        db = {}

    sample_id = BARCODE_MAP.get(barcode_id, f"Unlisted_{barcode_id}")

    if sample_id not in db:
        db[sample_id] = {
            "genes": {},
            "total_reads": 0,
            "lib_counts": {}
        }

    save = pysam.set_verbosity(0)
    bam = pysam.AlignmentFile(new_bam_file, "rb")
    pysam.set_verbosity(save)

    chunk_reads = 0

    # ⭐ prevents multi-counting same read within one BAM
    seen_reads = set()

    for read in bam:

        # ===============================
        # FIXED FILTERING (CRITICAL FIX)
        # ===============================
        if (
            read.is_unmapped
            or read.is_secondary
            or read.is_supplementary
        ):
            continue

        # avoid counting same read multiple times
        if read.query_name in seen_reads:
            continue
        seen_reads.add(read.query_name)

        chunk_reads += 1

        ref_name = read.reference_name
        ref_len = bam.get_reference_length(ref_name)

        coverage = (
            (read.reference_end - read.reference_start)
            / ref_len
        ) * 100.0

        nm = read.get_tag("NM")
        align_len = read.query_alignment_length
        if align_len == 0:
            continue

        identity = (1.0 - (nm / align_len)) * 100.0

        if coverage < 50:
            continue

        # ---------------- Gene stats ----------------
        if ref_name not in db[sample_id]["genes"]:
            db[sample_id]["genes"][ref_name] = {
                "n": 0,
                "cov": 0.0,
                "id": 0.0
            }

        entry = db[sample_id]["genes"][ref_name]
        entry["n"] += 1
        entry["cov"] += coverage
        entry["id"] += identity

        # ---------------- Library counts ----------------
        lib_tag = REF_META.get(ref_name, "Unknown")
        current_count = db[sample_id]["lib_counts"].get(lib_tag, 0)
        db[sample_id]["lib_counts"][lib_tag] = current_count + 1

    bam.close()

    db[sample_id]["total_reads"] += chunk_reads

    # Save state
    with open(STATE_FILE, 'w') as f:
        json.dump(db, f, indent=4)

    save_csv_report(db)
    render_terminal(db, barcode_id)


# ==============================================================================
# CSV REPORT
# ==============================================================================
def save_csv_report(db):

    with open(REPORT_FILE, 'w', newline='') as f:
        writer = csv.writer(f)

        writer.writerow([
            "Sample", "Library", "Gene_ID",
            "Valid_Reads", "Avg_Cov", "Avg_ID", "Status"
        ])

        for sample in sorted(db.keys()):
            for gene, stats in db[sample]["genes"].items():

                n = stats["n"]
                if n == 0:
                    continue

                avg_cov = stats["cov"] / n
                avg_id = stats["id"] / n

                if avg_cov <= 90.0 or avg_id <= 90.0:
                    continue

                lib_tag = REF_META.get(gene, "Unknown")

                if avg_id > 95:
                    status = "STRICT_PASS (>95% ID)"
                else:
                    status = "GOOD_PASS (>90% ID)"

                writer.writerow([
                    sample,
                    lib_tag,
                    gene,
                    n,
                    f"{avg_cov:.1f}",
                    f"{avg_id:.1f}",
                    status
                ])


# ==============================================================================
# TERMINAL DASHBOARD (UNCHANGED)
# ==============================================================================
def render_terminal(db, current_barcode):

    os.system('clear')

    print("="*100)
    print(f" MGF 35K LIVE DASHBOARD | Latest Chunk: {current_barcode} | Report Saved: {REPORT_FILE}")
    print("="*100)

    for sample in sorted(db.keys()):

        data = db[sample]
        total_r = data["total_reads"]

        if total_r == 0:
            continue

        print(f"\n SAMPLE: {sample} (Reads: {total_r})")

        expected = EXPECTED_CONTENT.get(sample, [])
        lib_dist = data.get("lib_counts", {})

        flags = []
        for lib, count in lib_dist.items():
            perc = (count / total_r) * 100
            if expected and lib not in expected and perc > 1.0:
                flags.append(f"{lib} ({perc:.1f}%)")

        if flags:
            print(f" \033[91m[!] WARNING: Unexpected Library Detected: {', '.join(flags)}\033[0m")

        print("-"*100)

        tiers = {
            "90/95 (Strict)": defaultdict(set),
            "90/90 (Good)": defaultdict(set),
            "80/90 (Okay)": defaultdict(set)
        }

        valid_counts = defaultdict(list)

        for gene, stats in data["genes"].items():

            n = stats["n"]
            avg_cov = stats["cov"] / n
            avg_id = stats["id"] / n
            lib = REF_META.get(gene, "Unknown")

            if avg_cov > 90 and avg_id > 95:
                tiers["90/95 (Strict)"][lib].add(gene)

            if avg_cov > 90 and avg_id > 90:
                tiers["90/90 (Good)"][lib].add(gene)
                valid_counts[lib].append(n)

            if avg_cov > 80 and avg_id > 90:
                tiers["80/90 (Okay)"][lib].add(gene)

        all_libs = sorted(LIB_TOTALS.keys())

        header = f"{'Tier':<15} | " + " | ".join([f"{l:<14}" for l in all_libs])
        print(header)
        print("-"*len(header))

        for tier_name, tier_data in tiers.items():
            row = f"{tier_name:<15} | "
            for l in all_libs:
                found = len(tier_data[l])
                total = LIB_TOTALS[l]
                perc = (found/total)*100 if total > 0 else 0
                row += f"{found}/{total} ({int(perc)}%) | "
            print(row)

        print("   Diversity (Reads/Gene in 'Good' Tier):")
        div_row = "   "
        for l in all_libs:
            counts = valid_counts[l]
            stats = (
                f"µ={int(np.mean(counts))} med={int(np.median(counts))}"
                if counts else "No Data"
            )
            div_row += f"{l}: {stats} | "
        print(div_row)

    print("\n" + "="*100)
    print(" Watching for next chunk...")


# ==============================================================================
if __name__ == "__main__":

    if len(REF_META) == 0:
        load_reference_metadata()

    if len(sys.argv) < 3:
        print("Usage: python live_dashboard_35k.py <bam> <barcode>")
    else:
        update_dashboard(sys.argv[1], sys.argv[2])
