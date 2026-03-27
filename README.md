# UniProt Toolkit

Two scripts for downloading and merging UniProt reference proteome FASTA files.

| File | Description |
|---|---|
| `uniprot_downloader.py` | Download `.fasta.gz` files from UniProt FTP |
| `uniprot_merger.py` | Merge downloaded `.fasta.gz` files into one FASTA |
| `uniprot_config.ini` | Shared config for both scripts (auto-loaded) |
| `example_include_ids.txt` | Example ID list for `--include` |
| `example_exclude_ids.txt` | Example ID list for `--exclude` |

**Requirements:** Python 3.9+, no external dependencies (stdlib only)

**FTP source:** https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/

---

## Typical Workflow

**Step 1** — Edit `uniprot_config.ini` to configure both scripts (optional).

**Step 2** — Download FASTA files:
```bash
python uniprot_downloader.py
```

**Step 3** — Merge into a single FASTA file:
```bash
python uniprot_merger.py
```

Output structure:
```
downloaded_files/
  Eukaryota/
    UP000005640_9606.fasta.gz              # canonical (protein) sequences
    UP000005640_9606_additional.fasta.gz   # isoform sequences
    UP000005640_9606_DNA.fasta.gz          # DNA sequences
  Bacteria/
    ...
merged.fasta                               # merged output
```

---

## Part 1 — Downloader (`uniprot_downloader.py`)

### Quick Start

```bash
# Download all 3 FASTA types for all Eukaryota proteomes (default)
python uniprot_downloader.py

# Download only specific proteomes
python uniprot_downloader.py --include example_include_ids.txt
```

### FASTA Type Flags

**Rule:**
- **No flags** → download **all three** types (canonical + additional + DNA)
- **One or more flags** → download **only** those types

| Flag | File pattern | Description |
|---|---|---|
| `--canonical` | `UP*_TAXID.fasta.gz` | Protein sequences (canonical) |
| `--additional` | `UP*_TAXID_additional.fasta.gz` | Isoform / alternative sequences |
| `--dna` | `UP*_TAXID_DNA.fasta.gz` | DNA / gene sequences |

Flags are combinable:
```bash
python uniprot_downloader.py                       # all three (default)
python uniprot_downloader.py --canonical           # canonical only
python uniprot_downloader.py --canonical --dna     # canonical + DNA
python uniprot_downloader.py --additional          # isoforms only
```

### Kingdom Selection

Default is Eukaryota. Available values: `eukaryota` `bacteria` `archaea` `viruses` `all`

```bash
python uniprot_downloader.py --kingdom bacteria
python uniprot_downloader.py --kingdom bacteria archaea
python uniprot_downloader.py --kingdom all
```

### Filtering by Proteome ID

```bash
python uniprot_downloader.py --include my_ids.txt
python uniprot_downloader.py --exclude skip_ids.txt
python uniprot_downloader.py --include my_ids.txt --exclude skip_ids.txt
```

ID list file format — one UP ID per line, `#` starts a comment:
```
# Human and mouse
UP000005640   # Homo sapiens
UP000000589   # Mus musculus
```

### Other Options

| Flag | Description |
|---|---|
| `--output DIR` | Save files to `DIR` (default: `./downloaded_files`) |
| `--dry-run` | List what would be downloaded — no files are written |
| `--force` | Re-download files that already exist locally |
| `--config FILE` | Use a specific config file (default: `uniprot_config.ini`) |

### Config File — `[download]` section

```ini
[download]
kingdom    = eukaryota
canonical  = false    # all three false → download all types
additional = false
dna        = false
# include  = example_include_ids.txt   # comment out to download all proteomes
# exclude  = example_exclude_ids.txt
output     = ./downloaded_files
dry_run    = false
force      = false
```

CLI flags always override config file values.

---

## Part 2 — Merger (`uniprot_merger.py`)

### Quick Start

```bash
# Merge all .fasta.gz files in ./downloaded_files/Eukaryota/ into merged.fasta
python uniprot_merger.py
```

Files are read as streams — no temporary decompressed files are written to disk.

### FASTA Type Flags

Same logic as the downloader.

**Rule:**
- **No flags** → merge **all three** types (canonical + additional + DNA)
- **One or more flags** → merge **only** those types

```bash
python uniprot_merger.py                       # all three (default)
python uniprot_merger.py --canonical           # canonical only
python uniprot_merger.py --canonical --dna     # canonical + DNA
python uniprot_merger.py --additional          # isoforms only
```

### Input / Output

| Flag | Description | Default |
|---|---|---|
| `--input DIR` | Directory to search for `.fasta.gz` files (recursive) | `./downloaded_files/Eukaryota` |
| `--output FILE` | Output FASTA file path | `./merged.fasta` |

```bash
python uniprot_merger.py --input ./downloaded_files/Bacteria --output bacteria.fasta
python uniprot_merger.py --canonical --output canonical_only.fasta
```

### Other Options

| Flag | Description |
|---|---|
| `--force` | Overwrite the output file if it already exists |
| `--config FILE` | Use a specific config file (default: `uniprot_config.ini`) |

### Config File — `[merge]` section

```ini
[merge]
input      = ./downloaded_files/Eukaryota
output     = ./merged.fasta
canonical  = false    # all three false → merge all types
additional = false
dna        = false
force      = false
```

CLI flags always override config file values.

### Reading the Output in Python

With BioPython:
```python
from Bio import SeqIO

for record in SeqIO.parse("merged.fasta", "fasta"):
    print(record.id, len(record.seq))
```

Without BioPython (stdlib only):
```python
import gzip
from pathlib import Path

def read_fasta_gz(path):
    with gzip.open(path, "rt") as f:
        seq_id, seq = None, []
        for line in f:
            if line.startswith(">"):
                if seq_id:
                    yield seq_id, "".join(seq)
                seq_id = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if seq_id:
            yield seq_id, "".join(seq)

for gz in Path("./downloaded_files").rglob("*.fasta.gz"):
    for pid, seq in read_fasta_gz(gz):
        print(pid, len(seq))
```
