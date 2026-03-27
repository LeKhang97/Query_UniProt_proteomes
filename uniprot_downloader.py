#!/usr/bin/env python3
"""
UniProt Proteome Downloader
Query and download FASTA files from UniProt reference proteomes FTP.
"""

import argparse
import configparser
import gzip
import sys
import re
import urllib.request
import urllib.error
from pathlib import Path
from typing import Optional


BASE_FTP = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes"

KINGDOMS = {
    "eukaryota": "Eukaryota",
    "bacteria":  "Bacteria",
    "archaea":   "Archaea",
    "viruses":   "Viruses",
}

FILE_TYPES = {
    "fasta":         ".fasta.gz",
    "additional":    "_additional.fasta.gz",   # isoforms, variants, etc.
    "dat":           ".dat.gz",
    "idmapping":     "_idmapping.dat.gz",
    "oln":           "_oln.dat.gz",
    "dna":           "_DNA.fasta.gz",
    "gene2acc":      "_gene2acc.gz",
}


# ─── FTP helpers ─────────────────────────────────────────────────────────────

def fetch_html(url: str) -> str:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "UniProtDownloader/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        print(f"[ERROR] HTTP {e.code} fetching {url}", file=sys.stderr)
        return ""
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        return ""


def list_proteome_ids(kingdom_url: str) -> list[str]:
    """Return all UP* folder names under a kingdom URL."""
    html = fetch_html(kingdom_url + "/")
    return sorted(set(re.findall(r"UP\d+", html)))


def list_files_in_proteome(proteome_url: str) -> list[str]:
    """Return all filenames inside a proteome folder."""
    html = fetch_html(proteome_url + "/")
    return re.findall(r'href="([^"]+)"', html)


def find_local_file(directory: Path, up_id: str, file_suffix: str) -> Optional[Path]:
    """Check if a file for this proteome already exists in the local directory.

    Distinguishes between:
      .fasta.gz            → UP000005242.fasta.gz          (digits only before .fasta.gz)
      _additional.fasta.gz → UP000005242_additional.fasta.gz
      _DNA.fasta.gz        → UP000005242_DNA.fasta.gz
    """
    if file_suffix == ".fasta.gz":
        for f in directory.glob(f"{up_id}_*.fasta.gz"):
            if re.match(rf"{up_id}_\d+\.fasta\.gz$", f.name):
                return f
    else:
        for f in directory.glob(f"{up_id}_*{file_suffix}"):
            return f
    return None


def find_fasta_file(proteome_url: str, up_id: str, file_suffix: str) -> Optional[str]:
    """Find the canonical fasta filename for a given proteome (matches UP*_TAXID.fasta.gz)."""
    files = list_files_in_proteome(proteome_url)
    for f in files:
        # Canonical: UP000005640_9606.fasta.gz  (not _additional, not _DNA)
        if file_suffix == ".fasta.gz":
            if re.match(rf"{up_id}_\d+\.fasta\.gz$", f):
                return f
        else:
            if f.endswith(file_suffix) and f.startswith(up_id):
                return f
    return None


# ─── Download ────────────────────────────────────────────────────────────────

def download_file(url: str, dest: Path, resume: bool = True) -> bool:
    """Download url → dest, with basic resume support."""
    existing = dest.stat().st_size if dest.exists() else 0
    headers = {"User-Agent": "UniProtDownloader/1.0"}
    if resume and existing > 0:
        headers["Range"] = f"bytes={existing}-"

    try:
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=60) as resp:
            total_raw = resp.headers.get("Content-Length") or resp.headers.get("Content-Range", "").split("/")[-1]
            total = int(total_raw) if total_raw and total_raw.isdigit() else None

            mode = "ab" if existing > 0 else "wb"
            downloaded = existing
            with open(dest, mode) as f:
                while True:
                    chunk = resp.read(1024 * 256)
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total:
                        pct = downloaded / (total + existing) * 100
                        bar = "█" * int(pct / 2) + "░" * (50 - int(pct / 2))
                        print(f"\r  [{bar}] {pct:5.1f}%  {downloaded/1e6:.1f} MB", end="", flush=True)
        print()
        return True
    except Exception as e:
        print(f"\n  [ERROR] Download failed: {e}", file=sys.stderr)
        return False


# ─── Config file ─────────────────────────────────────────────────────────────

DEFAULT_CONFIG_FILE = "uniprot_config.ini"


def load_config(path: str) -> dict:
    """Parse an INI config file and return a flat dict of settings."""
    parser = configparser.ConfigParser(inline_comment_prefixes=("#", ";"))
    try:
        read = parser.read(path, encoding="utf-8")
        if not read:
            print(f"[ERROR] Config file not found: {path}", file=sys.stderr)
            sys.exit(1)
    except configparser.Error as e:
        print(f"[ERROR] Failed to parse config file: {e}", file=sys.stderr)
        sys.exit(1)

    cfg: dict = {}
    if not parser.has_section("download"):
        print(f"[ERROR] Config file must have a [download] section.", file=sys.stderr)
        sys.exit(1)

    sec = parser["download"]

    # kingdom: space- or comma-separated values on one line
    if "kingdom" in sec:
        cfg["kingdom"] = re.split(r"[\s,]+", sec["kingdom"].strip())

    for key in ("include", "exclude", "output"):
        if key in sec:
            cfg[key] = sec[key].strip()

    for key in ("canonical", "additional", "dna", "dry_run", "force"):
        if key in sec:
            cfg[key] = sec.getboolean(key)

    print(f"[INFO] Loaded config from {path}")
    return cfg


# ─── Load exclusion / inclusion lists ────────────────────────────────────────

def load_id_list(path: str) -> set[str]:
    ids = set()
    with open(path) as f:
        for line in f:
            # Split on # to remove inline comments
            line = line.split("#")[0].strip()
            if line:
                ids.add(line.upper())
    return ids


# ─── Main logic ──────────────────────────────────────────────────────────────

def run(args):
    # Resolve kingdoms
    if "all" in args.kingdom:
        selected_kingdoms = list(KINGDOMS.keys())
    else:
        selected_kingdoms = [k.lower() for k in args.kingdom]
        for k in selected_kingdoms:
            if k not in KINGDOMS:
                print(f"[ERROR] Unknown kingdom '{k}'. Choose from: {', '.join(KINGDOMS)} or 'all'")
                sys.exit(1)

    # File type(s) — mirror the same flag logic as fasta_merger:
    #   no flags  → all 3 types
    #   any flag  → only the flagged types
    any_flag = args.canonical or args.dna or args.additional
    include_types = {
        "fasta":      not any_flag or args.canonical,
        "dna":        not any_flag or args.dna,
        "additional": not any_flag or args.additional,
    }
    seen = set()
    file_suffixes = []
    for key, wanted in include_types.items():
        if wanted:
            s = FILE_TYPES[key]
            if s not in seen:
                file_suffixes.append(s)
                seen.add(s)

    type_labels = [k for k, v in include_types.items() if v]
    print(f"[INFO] File types to download: {', '.join(type_labels)}")

    # Load ID lists
    include_ids: Optional[set] = None
    exclude_ids: set = set()

    if args.include:
        include_ids = load_id_list(args.include)
        print(f"[INFO] Include list: {len(include_ids)} IDs from {args.include}")

    if args.exclude:
        exclude_ids = load_id_list(args.exclude)
        print(f"[INFO] Exclude list: {len(exclude_ids)} IDs from {args.exclude}")

    # Output dir
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Dry-run summary
    total_downloaded = 0
    total_skipped = 0
    total_failed = 0

    for kingdom_key in selected_kingdoms:
        kingdom_name = KINGDOMS[kingdom_key]
        kingdom_url = f"{BASE_FTP}/{kingdom_name}"
        kingdom_dir = out_dir / kingdom_name
        kingdom_dir.mkdir(exist_ok=True)

        print(f"\n{'═'*60}")
        print(f"  Kingdom: {kingdom_name}")
        print(f"{'═'*60}")

        print("  Fetching proteome list...", end="", flush=True)
        all_ids = list_proteome_ids(kingdom_url)
        print(f" {len(all_ids)} proteomes found.")

        # Filter
        if include_ids is not None:
            target_ids = [i for i in all_ids if i in include_ids]
            print(f"  Filtered to {len(target_ids)} IDs (include list)")
        else:
            target_ids = all_ids

        target_ids = [i for i in target_ids if i not in exclude_ids]
        if exclude_ids:
            print(f"  After exclusions: {len(target_ids)} IDs")

        if args.dry_run:
            print(f"\n  [DRY RUN] Would download {len(target_ids)} proteomes ({', '.join(file_suffixes)}):")
            for i in target_ids:
                print(f"    {i}")
            continue

        for idx, up_id in enumerate(target_ids, 1):
            proteome_url = f"{kingdom_url}/{up_id}"
            print(f"\n  [{idx}/{len(target_ids)}] {up_id}")

            for file_suffix in file_suffixes:
                # Check local folder first — avoids unnecessary HTTP requests
                if not args.force:
                    local = find_local_file(kingdom_dir, up_id, file_suffix)
                    if local:
                        print(f"  [SKIP] {local.name} already exists (use --force to re-download)")
                        total_skipped += 1
                        continue

                fname = find_fasta_file(proteome_url, up_id, file_suffix)
                if not fname:
                    print(f"  [WARN] No {file_suffix} file found for {up_id}, skipping.")
                    total_skipped += 1
                    continue

                dest = kingdom_dir / fname
                file_url = f"{proteome_url}/{fname}"

                print(f"  → {fname}")
                ok = download_file(file_url, dest, resume=True)
                if ok:
                    total_downloaded += 1
                else:
                    total_failed += 1

    # Summary
    print(f"\n{'═'*60}")
    print(f"  Summary")
    print(f"{'═'*60}")
    print(f"  Downloaded : {total_downloaded}")
    print(f"  Skipped    : {total_skipped}")
    print(f"  Failed     : {total_failed}")
    print(f"  Output dir : {out_dir.resolve()}")


# ─── CLI ─────────────────────────────────────────────────────────────────────

def main():
    # ── Pre-parse to find --config before building the full parser ──
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", "-c", metavar="FILE", default=None)
    pre_args, _ = pre.parse_known_args()

    # ── Determine config file to load ──
    cfg: dict = {}
    config_path = pre_args.config
    if config_path is None and Path(DEFAULT_CONFIG_FILE).exists():
        config_path = DEFAULT_CONFIG_FILE
    if config_path:
        cfg = load_config(config_path)

    parser = argparse.ArgumentParser(
        prog="uniprot_downloader",
        description="Download FASTA (and other) files from UniProt reference proteomes FTP.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Use a config file
  python uniprot_downloader.py --config uniprot_config.ini

  # Config file is auto-loaded if named 'uniprot_config.ini' in current dir
  python uniprot_downloader.py

  # CLI args always override config file
  python uniprot_downloader.py --config my.ini --kingdom bacteria

  # Download all Eukaryota FASTA (default)
  python uniprot_downloader.py

  # Download Bacteria + Archaea FASTA
  python uniprot_downloader.py --kingdom bacteria archaea

  # Download all kingdoms
  python uniprot_downloader.py --kingdom all

  # Only download specific IDs
  python uniprot_downloader.py --include my_ids.txt

  # Download all Eukaryota except some
  python uniprot_downloader.py --kingdom eukaryota --exclude skip_ids.txt

  # Download all 3 types (canonical + additional + DNA) — default
  python uniprot_downloader.py

  # Download canonical sequences only
  python uniprot_downloader.py --canonical

  # Download canonical + DNA
  python uniprot_downloader.py --canonical --dna

  # Download isoforms only
  python uniprot_downloader.py --additional

  # Dry run — list what would be downloaded
  python uniprot_downloader.py --dry-run

  # Force re-download existing files
  python uniprot_downloader.py --force

ID list file format (one UP ID per line, # = comment):
  # My proteomes of interest
  UP000005640
  UP000006548
  UP000000625
        """
    )

    parser.add_argument(
        "--config", "-c",
        metavar="FILE",
        help=f"INI config file (auto-loaded if '{DEFAULT_CONFIG_FILE}' exists in current dir)."
    )

    parser.add_argument(
        "--kingdom", "-k",
        nargs="+",
        default=cfg.get("kingdom", ["eukaryota"]),
        metavar="KINGDOM",
        help="Kingdom(s) to download: eukaryota, bacteria, archaea, viruses, all (default: eukaryota)"
    )

    parser.add_argument(
        "--include", "-i",
        default=cfg.get("include", None),
        metavar="FILE",
        help="Text file with UP IDs to include (one per line). Default: all IDs."
    )

    parser.add_argument(
        "--exclude", "-e",
        default=cfg.get("exclude", None),
        metavar="FILE",
        help="Text file with UP IDs to exclude (one per line)."
    )

    parser.add_argument(
        "--output", "-o",
        default=cfg.get("output", "./downloaded_files"),
        metavar="DIR",
        help="Output directory (default: ./downloaded_files)"
    )

    parser.add_argument(
        "--dry-run", "-n",
        action="store_true",
        default=cfg.get("dry_run", False),
        help="List what would be downloaded without actually downloading."
    )

    parser.add_argument(
        "--canonical",
        action="store_true",
        default=cfg.get("canonical", False),
        help="Download canonical sequences (*_TAXID.fasta.gz)."
    )

    parser.add_argument(
        "--additional", "-a",
        action="store_true",
        default=cfg.get("additional", False),
        help="Download isoform sequences (*_additional.fasta.gz)."
    )

    parser.add_argument(
        "--dna",
        action="store_true",
        default=cfg.get("dna", False),
        help="Download DNA sequences (*_DNA.fasta.gz)."
    )

    parser.add_argument(
        "--force", "-f",
        action="store_true",
        default=cfg.get("force", False),
        help="Re-download files that already exist locally."
    )

    args = parser.parse_args()
    run(args)


if __name__ == "__main__":
    main()
