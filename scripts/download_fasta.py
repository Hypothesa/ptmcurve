"""
Download FASTA files from Ensembl for all ENSP accessions
found in a MaxQuant Phospho (STY)Sites.txt file.
"""

import re
import time
import requests
import pandas as pd
from pathlib import Path
from tqdm import tqdm

# ── config ────────────────────────────────────────────────────────────────────
INPUT_FILE  = "../data/Phospho (STY)Sites.txt"
OUTPUT_DIR  = Path("fasta_downloads")
BATCH_SIZE  = 50       # Ensembl REST accepts up to 50 IDs per POST
SLEEP_SEC   = 0.35     # polite delay between requests
OUTPUT_DIR.mkdir(exist_ok=True)

# ── 1. parse all ENSP IDs ─────────────────────────────────────────────────────
df = pd.read_csv(INPUT_FILE, sep="\t", usecols=["Proteins"], low_memory=False)

ensp_pattern = re.compile(r"ENSP\d+")

all_ensp: set[str] = set()
for cell in df["Proteins"].dropna():
    all_ensp.update(ensp_pattern.findall(cell))

# drop bovine contaminants (ENSBTAP) if you only want human
human_ensp = sorted(e for e in all_ensp if not e.startswith("ENSBTAP"))

print(f"Found {len(all_ensp)} total ENSP IDs ({len(human_ensp)} human)")

# ── 2. batch-fetch sequences from Ensembl REST ────────────────────────────────
ENSEMBL_URL = "https://rest.ensembl.org/sequence/id"
HEADERS     = {"Content-Type": "application/json", "Accept": "text/x-fasta"}

def fetch_batch(ids: list[str]) -> str:
    """POST a batch of ENSP IDs to Ensembl and return concatenated FASTA."""
    payload = {"ids": ids}
    r = requests.post(ENSEMBL_URL, json=payload, headers=HEADERS, timeout=60)
    if r.status_code == 200:
        return r.text
    # 400 can mean some IDs are retired — fall back to one-by-one
    if r.status_code in (400, 404):
        return ""
    r.raise_for_status()
    return ""


def fetch_single(ensp_id: str) -> str:
    """GET a single ENSP ID; returns empty string if not found."""
    url = f"https://rest.ensembl.org/sequence/id/{ensp_id}"
    r = requests.get(url, headers={"Accept": "text/x-fasta"}, timeout=30)
    if r.status_code == 200:
        return r.text
    return ""   # retired / not found — skip silently


# ── 3. download in batches, write one combined FASTA ─────────────────────────
combined_fasta = OUTPUT_DIR / "all_proteins.fasta"
failed: list[str] = []

with open(combined_fasta, "w") as fout:
    batches = [human_ensp[i:i+BATCH_SIZE] for i in range(0, len(human_ensp), BATCH_SIZE)]

    for batch in tqdm(batches, desc="Downloading FASTA", unit="batch"):
        fasta_text = fetch_batch(batch)
        time.sleep(SLEEP_SEC)

        if fasta_text:
            fout.write(fasta_text)
        else:
            # fallback: fetch individually
            for ensp_id in batch:
                seq = fetch_single(ensp_id)
                if seq:
                    fout.write(seq)
                else:
                    failed.append(ensp_id)
                time.sleep(SLEEP_SEC)

# # ── 4. also write one FASTA per protein (optional) ───────────────────────────
# print("Splitting into per-protein FASTA files...")
# current_header, current_seq = None, []
#
# with open(combined_fasta) as fin:
#     for line in fin:
#         if line.startswith(">"):
#             if current_header:
#                 ensp_id = re.search(r"ENSP\d+", current_header)
#                 fname   = OUTPUT_DIR / f"{ensp_id.group()}.fasta" if ensp_id else None
#                 if fname:
#                     fname.write_text(current_header + "".join(current_seq))
#             current_header = line
#             current_seq    = []
#         else:
#             current_seq.append(line)
#     # write last
#     if current_header:
#         ensp_id = re.search(r"ENSP\d+", current_header)
#         fname   = OUTPUT_DIR / f"{ensp_id.group()}.fasta" if ensp_id else None
#         if fname:
#             fname.write_text(current_header + "".join(current_seq))

# ── 5. report ─────────────────────────────────────────────────────────────────
print(f"\nDone. Combined FASTA: {combined_fasta}")
print(f"Per-protein FASTAs:  {OUTPUT_DIR}/ENSP*.fasta")
if failed:
    failed_path = OUTPUT_DIR / "failed_ids.txt"
    failed_path.write_text("\n".join(failed))
    print(f"Failed ({len(failed)} IDs): {failed_path}")
