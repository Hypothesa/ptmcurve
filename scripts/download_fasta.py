"""
Download FASTA files from Ensembl for all ENSP accessions
found in a MaxQuant Phospho (STY)Sites.txt file.

Usage:
    python download_fasta.py -i "Phospho (STY)Sites.txt" -o all_proteins.fasta
"""

import re
import sys
import time
import argparse
import requests
import pandas as pd
from pathlib import Path
from tqdm import tqdm

BATCH_SIZE = 50
SLEEP_SEC = 0.35
ENSEMBL_URL = "https://rest.ensembl.org/sequence/id"
HEADERS = {"Content-Type": "application/json", "Accept": "text/x-fasta"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download FASTA from Ensembl for all ENSP IDs in a MaxQuant Phospho(STY)Sites.txt."
    )
    parser.add_argument(
        "-i", "--input", required=True, help="Path to Phospho (STY)Sites.txt"
    )
    parser.add_argument(
        "-o", "--output", required=True, help="Output combined FASTA file path"
    )
    return parser.parse_args()


def fetch_batch(ids: list[str]) -> str:
    r = requests.post(ENSEMBL_URL, json={"ids": ids}, headers=HEADERS, timeout=60)
    if r.status_code == 200:
        return r.text
    if r.status_code in (400, 404):
        return ""
    r.raise_for_status()
    return ""


def fetch_single(ensp_id: str) -> str:
    r = requests.get(
        f"https://rest.ensembl.org/sequence/id/{ensp_id}",
        headers={"Accept": "text/x-fasta"},
        timeout=30,
    )
    return r.text if r.status_code == 200 else ""


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    output_path = Path(args.output)

    if not input_path.exists():
        print(f"Error: input file '{input_path}' not found.", file=sys.stderr)
        sys.exit(1)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    # ── 1. parse ENSP IDs ────────────────────────────────────────────────────
    df = pd.read_csv(input_path, sep="\t", usecols=["Proteins"], low_memory=False)
    ensp_pattern = re.compile(r"ENSP\d+")
    all_ensp: set[str] = set()
    for cell in df["Proteins"].dropna():
        all_ensp.update(ensp_pattern.findall(cell))

    human_ensp = sorted(e for e in all_ensp if not e.startswith("ENSBTAP"))
    print(f"Found {len(all_ensp)} total ENSP IDs ({len(human_ensp)} human)")

    # ── 2. download ───────────────────────────────────────────────────────────
    failed: list[str] = []
    batches = [
        human_ensp[i : i + BATCH_SIZE] for i in range(0, len(human_ensp), BATCH_SIZE)
    ]

    with open(output_path, "w") as fout:
        for batch in tqdm(batches, desc="Downloading FASTA", unit="batch"):
            fasta_text = fetch_batch(batch)
            time.sleep(SLEEP_SEC)
            if fasta_text:
                fout.write(fasta_text)
            else:
                for ensp_id in batch:
                    seq = fetch_single(ensp_id)
                    if seq:
                        fout.write(seq)
                    else:
                        failed.append(ensp_id)
                    time.sleep(SLEEP_SEC)

    # ── 3. report ─────────────────────────────────────────────────────────────
    print(f"\nDone. Combined FASTA: {output_path}")
    if failed:
        failed_path = output_path.with_suffix(".failed.txt")
        failed_path.write_text("\n".join(failed))
        print(f"Failed ({len(failed)} IDs): {failed_path}")


if __name__ == "__main__":
    main()
