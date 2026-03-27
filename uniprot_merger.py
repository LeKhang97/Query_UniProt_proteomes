#!/usr/bin/env python3
"""
UniProt FASTA Merger

Merge sequences from .fasta.gz files into a single FASTA file.
Reads gzip files as streams — no decompression to disk.

File type classification:
  canonical   : UP000005640_9606.fasta.gz          (digits only before .fasta.gz)
  additional  : UP000005640_9606_additional.fasta.gz
  dna         : UP000005640_9606_DNA.fasta.gz

Flag behaviour:
  no flags            → include ALL types (canonical + additional + dna)
  --canonical         → canonical only
  --dna               → dna only
  --additional        → additional only
  --canonical --dna   → canonical + dna
  (all 3 flags)       → same as no flags
"""

import argparse
import configparser
import gzip
import re
import sys
from pathlib import Path


DEFAULT_CONFIG_FILE = "uniprot_config.ini"


def load_config(path: str) -> dict:
    """Read the [merge] section from an INI config file."""
    parser = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    try:
        read = parser.read(path, encoding="utf-8")
        if not read:
            print(f"[ERROR] Config file not found: {path}", file=sys.stderr)
            sys.exit(1)
    except configparser.Error as e:
        print(f"[ERROR] Failed to parse config file: {e}", file=sys.stderr)
        sys.exit(1)

    if not parser.has_section("merge"):
        return {}  # [merge] section is optional

    cfg: dict = {}
    sec = parser["merge"]
    for key in ("input", "output"):
        if key in sec:
            cfg[key] = sec[key].strip()
    for key in ("canonical", "additional", "dna", "force"):
        if key in sec:
            cfg[key] = sec.getboolean(key)
    print(f"[INFO] Loaded config from {path}")
    return cfg


# ─── File type classification ─────────────────────────────────────────────────

_RE_DNA        = re.compile(r"_DNA\.fasta\.gz$")
_RE_ADDITIONAL = re.compile(r"_additional\.fasta\.gz$")
_RE_CANONICAL  = re.compile(r"UP\d+_\d+\.fasta\.gz$")


def classify_file(path: Path) -> str | None:
    """Return 'canonical', 'additional', 'dna', or None if unrecognised."""
    name = path.name
    if _RE_DNA.search(name):
        return "dna"
    if _RE_ADDITIONAL.search(name):
        return "additional"
    if _RE_CANONICAL.search(name):
        return "canonical"
    return None


# ─── Streaming reader ─────────────────────────────────────────────────────────

def iter_fasta_lines(gz_path: Path):
    """Yield text lines from a .fasta.gz file without decompressing to disk."""
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        yield from fh


# ─── Main logic ───────────────────────────────────────────────────────────────

def run(args):
    input_dir = Path(args.input)
    if not input_dir.exists():
        print(f"[ERROR] Input directory not found: {input_dir}", file=sys.stderr)
        sys.exit(1)

    # Determine which types to include.
    # If no flag is set → include all; if any flag is set → include only those.
    any_flag = args.canonical or args.dna or args.additional
    include = {
        "canonical":  not any_flag or args.canonical,
        "dna":        not any_flag or args.dna,
        "additional": not any_flag or args.additional,
    }

    type_labels = [t for t, v in include.items() if v]
    print(f"[INFO] File types to merge : {', '.join(type_labels)}")

    # Collect and classify all .fasta.gz files under input_dir
    all_gz = sorted(input_dir.rglob("*.fasta.gz"))
    selected = [f for f in all_gz if include.get(classify_file(f), False)]

    if not selected:
        print("[WARN] No matching .fasta.gz files found.", file=sys.stderr)
        sys.exit(0)

    print(f"[INFO] Files to process     : {len(selected)}")

    # Output path
    out_path = Path(args.output)
    if out_path.exists() and not args.force:
        print(
            f"[ERROR] Output file already exists: {out_path}\n"
            f"        Use --force to overwrite.",
            file=sys.stderr,
        )
        sys.exit(1)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Merge — stream each gz file directly into the output
    total_seqs = 0
    total_files_ok = 0
    with open(out_path, "w", encoding="utf-8") as out_fh:
        for idx, gz_path in enumerate(selected, 1):
            rel = gz_path.relative_to(input_dir)
            print(f"  [{idx:>{len(str(len(selected)))}}/{len(selected)}] {rel} ... ", end="", flush=True)
            try:
                seq_count = 0
                last_line = ""
                for line in iter_fasta_lines(gz_path):
                    out_fh.write(line)
                    if line.startswith(">"):
                        seq_count += 1
                    last_line = line
                # Ensure the file ends with a newline before the next file starts
                if last_line and not last_line.endswith("\n"):
                    out_fh.write("\n")
                print(f"{seq_count} sequences")
                total_seqs += seq_count
                total_files_ok += 1
            except Exception as e:
                print(f"FAILED ({e})", file=sys.stderr)

    print(f"\n{'═'*60}")
    print(f"  Summary")
    print(f"{'═'*60}")
    print(f"  Files processed  : {total_files_ok}/{len(selected)}")
    print(f"  Total sequences  : {total_seqs}")
    print(f"  Output file      : {out_path.resolve()}")


# ─── CLI ──────────────────────────────────────────────────────────────────────

def main():
    # ── Pre-parse to find --config before building the full parser ──
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", "-c", metavar="FILE", default=None)
    pre_args, _ = pre.parse_known_args()

    cfg: dict = {}
    config_path = pre_args.config
    if config_path is None and Path(DEFAULT_CONFIG_FILE).exists():
        config_path = DEFAULT_CONFIG_FILE
    if config_path:
        cfg = load_config(config_path)

    parser = argparse.ArgumentParser(
        prog="fasta_merger",
        description="Merge UniProt .fasta.gz files into a single FASTA file (no disk decompression).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
File type flags (combinable):
  No flags              Include ALL types  (canonical + additional + dna)
  --canonical           Include canonical sequences only
  --dna                 Include DNA sequences only
  --additional          Include isoform sequences only
  --canonical --dna     Include canonical + DNA
  All 3 flags           Same as no flags (include all)

Examples:
  # Merge all sequences (default)
  python fasta_merger.py

  # Merge canonical sequences only
  python fasta_merger.py --canonical

  # Merge canonical + DNA sequences
  python fasta_merger.py --canonical --dna

  # Merge all sequences from a custom directory
  python fasta_merger.py --input ./my_proteomes --output merged.fasta

  # Use a config file
  python fasta_merger.py --config uniprot_config.ini

  # Overwrite an existing output file
  python fasta_merger.py --canonical --force
        """
    )

    parser.add_argument(
        "--config", "-c",
        metavar="FILE",
        help=f"INI config file (auto-loaded if '{DEFAULT_CONFIG_FILE}' exists in current dir)."
    )

    parser.add_argument(
        "--input", "-i",
        default=cfg.get("input", "./downloaded_files/Eukaryota"),
        metavar="DIR",
        help="Directory containing .fasta.gz files (searched recursively, default: ./downloaded_files/Eukaryota)"
    )

    parser.add_argument(
        "--output", "-o",
        default=cfg.get("output", "./merged.fasta"),
        metavar="FILE",
        help="Output FASTA file path (default: ./merged.fasta)"
    )

    parser.add_argument(
        "--canonical",
        action="store_true",
        default=cfg.get("canonical", False),
        help="Include canonical sequences (*_TAXID.fasta.gz)."
    )

    parser.add_argument(
        "--dna",
        action="store_true",
        default=cfg.get("dna", False),
        help="Include DNA sequences (*_DNA.fasta.gz)."
    )

    parser.add_argument(
        "--additional",
        action="store_true",
        default=cfg.get("additional", False),
        help="Include isoform sequences (*_additional.fasta.gz)."
    )

    parser.add_argument(
        "--force", "-f",
        action="store_true",
        default=cfg.get("force", False),
        help="Overwrite the output file if it already exists."
    )

    args = parser.parse_args()
    run(args)


if __name__ == "__main__":
    main()
