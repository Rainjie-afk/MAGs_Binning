#!/usr/bin/env python3
"""Binning toolkit for Python 3.10+. Use COMMAND --help for inputs and options."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from contextlib import contextmanager
from itertools import chain
from pathlib import Path
from typing import Any, Iterable
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen


# Shared file handling. New local results are created exclusively so a typo in
# an output path cannot truncate a source file or an earlier analysis.
@contextmanager
def output(path, binary=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = path.open("xb") if binary else path.open("x", encoding="utf-8", newline="")
    try:
        with stream:
            yield stream
    except BaseException:
        path.unlink(missing_ok=True)
        raise


def files(folder, patterns):
    matches = sorted({p for pat in patterns for p in folder.glob(pat) if p.is_file()})
    if not matches:
        raise ValueError(f"No matching files in {folder} ({', '.join(patterns)})")
    return matches


def copy_file(src, dest):
    with src.open("rb") as inp, output(dest, binary=True) as out:
        shutil.copyfileobj(inp, out)


def read_pairs(args):
    for path in files(args.source, ["*_R[12].fastq.gz", "*_R[12].fq.gz"]):
        name = re.sub(r"_R([12])(?=\.f(?:ast)?q\.gz$)", r"_\1", path.name)
        copy_file(path, args.dest / name)


def verify(args):
    # ENA lists the mate checksums in read order in a single field.
    expected = {}
    if args.report:
        with args.report.open(encoding="utf-8-sig", newline="") as report:
            for row in csv.DictReader(report, delimiter="\t"):
                hashes = row["fastq_md5"].split(";")
                for i, digest in enumerate(hashes, 1):
                    suffix = f"_{i}" if len(hashes) > 1 else ""
                    expected[row["run_accession"] + suffix + ".fastq.gz"] = digest
        if not expected:
            raise ValueError("Empty ENA report")
    else:
        for path in files(args.source, ["*.fq.gz", "*.fastq.gz"]):
            sidecar = path.with_name(path.name + ".md5")
            parts = sidecar.read_text().split() if sidecar.exists() else []
            expected[path.name] = parts[0] if parts else None

    failed = 0
    for name, digest in expected.items():
        if Path(name).name != name:
            raise ValueError(f"Invalid filename: {name}")
        path = args.source / name
        if not path.is_file():
            status = "missing file"
        elif not digest:
            status = "missing checksum"
        else:
            checksum = hashlib.md5(usedforsecurity=False)
            with path.open("rb") as inp:
                for chunk in iter(lambda: inp.read(1024 * 1024), b""):
                    checksum.update(chunk)
            status = "OK" if checksum.hexdigest() == digest.lower() else "FAILED"
        print(name, status)
        failed += status != "OK"
    return int(bool(failed))


# Bin quality and selection
def checkm(args):
    with args.source.open(encoding="utf-8-sig", newline="") as inp, output(args.dest) as out:
        rows = csv.DictReader(inp, delimiter="\t")
        fields = {s.lower(): s for s in rows.fieldnames or []}
        if not {"genome", "completeness", "contamination"} <= fields.keys():
            raise ValueError("Expected genome, completeness and contamination columns")
        names = list(rows.fieldnames)
        if not args.list_only:
            if "Bins" not in names:
                names.append("Bins")
            writer = csv.DictWriter(out, names, delimiter="\t", lineterminator="\n")
            writer.writeheader()
        for row in rows:
            if (float(row[fields["completeness"]]) >= args.completeness and
                    float(row[fields["contamination"]]) <= args.contamination):
                name = row[fields["genome"]].strip()
                row["Bins"] = name if name.endswith((".fa", ".fna", ".fasta")) else name + ".fa"
                if args.list_only:
                    print(row["Bins"], file=out)
                else:
                    writer.writerow(row)


def collect(args):
    if args.names:
        with args.names.open(encoding="utf-8-sig") as inp:
            names = dict.fromkeys(line.strip() for line in inp if line.strip())
        if not names or any(Path(n).name != n for n in names):
            raise ValueError("Expected one bin filename per line")
        paths = [args.source / n for n in names]
    else:
        paths = files(args.source, ["**/*.fa"])
    if len({p.name for p in paths}) != len(paths):
        raise ValueError("Duplicate bin names. Prefix the sample names before collecting.")
    for p in paths:
        if not p.is_file():
            raise FileNotFoundError(p)
    for p in paths:
        copy_file(p, args.dest / p.name)


FASTA = ("*.fa", "*.fasta", "*.faa", "*.fna")


def prefix(args):
    # Keep underscores within sample names. Strip only the DAS Tool suffix.
    sample = args.sample or re.sub(r"(_DAS_Tool_refinement)?_DASTool_bins$", "",
                                   args.source.resolve().name)
    if not args.by_file and (not sample or Path(sample).name != sample or any(c.isspace() for c in sample)):
        raise ValueError("Provide a single sample identifier with --sample")
    for path in files(args.source, FASTA):
        label = path.stem if args.by_file else sample
        dest = args.dest / (path.name if args.by_file else f"{sample}_{path.name}")
        with path.open(encoding="utf-8-sig") as inp, output(dest) as out:
            for line in inp:
                if line.startswith(">") and (args.by_file or re.match(r">k\d+_", line)):
                    line = f">{label}_{line[1:]}"
                out.write(line)


def contig_map(args):
    with output(args.dest) as out:
        for path in files(args.source, ["*.fa"]):
            with path.open(encoding="utf-8-sig") as inp:
                for line in inp:
                    if line.startswith(">"):
                        print(line[1:].split()[0], path.stem, sep="\t", file=out)


# Read a plain list or a delimited table. In directory mode the bin is part
# of the lookup key because different bins may contain identical contig IDs.
def targets(args):
    groups = defaultdict(set)
    with args.ids.open(encoding="utf-8-sig", newline="") as inp:
        first = next((s for s in inp if s.strip()), "")
        sep = "\t" if "\t" in first else "," if "," in first else None
        lines = chain([first], inp)
        rows = csv.reader(lines, delimiter=sep) if sep else (s.split() for s in lines)
        header = [s.strip() for s in next(rows)]
        col = args.column or next((s for s in ("Seq_ID", "query", "#query", "ID")
                                   if s in header), None)
        index = header.index(col) if col else 0
        if not col:
            rows = chain([header], rows)
        group = header.index("ID") if args.source.is_dir() else None
        if group == index:
            raise ValueError("Directory input requires separate ID and Seq_ID columns")
        for row in rows:
            if not row:
                continue
            key = row[group].strip() if group is not None else ""
            value = row[index].strip().strip("'")
            if args.uniprot:
                value = accession(value)
            if value and value != "-":
                groups[key].add(value)
    if not groups:
        raise ValueError("No target IDs found")
    return groups


def extract(args):
    groups = targets(args)
    total = matched = missing = 0
    with output(args.dest) as out:
        for key, wanted in groups.items():
            path = args.source
            if path.is_dir():
                if not key or Path(key).name != key:
                    raise ValueError(f"Invalid bin ID: {key}")
                path = path / (key + args.extension)
            found = set()
            keep = False
            with path.open(encoding="utf-8-sig") as inp:
                for line in inp:
                    if line.startswith(">"):
                        total += 1
                        # Ignore Prodigal annotations and preserve the full header.
                        identifier = line[1:].split()[0]
                        if args.uniprot:
                            identifier = accession(identifier)
                        keep = identifier in wanted
                        if keep:
                            found.add(identifier)
                            matched += 1
                    if keep:
                        out.write(line.rstrip("\r\n") + "\n")
            missing += len(wanted - found)
    print(f"Checked {total} records, matched {matched}, missing {missing} target IDs")


# Two passes avoid loading a multi-million-row idxstats file into memory.
def rates(path):
    with path.open(encoding="utf-8-sig") as inp:
        for line in inp:
            row = line.split()
            if not row or row[0] == "*" or row[:2] == ["GeneID", "length"]:
                continue
            try:
                length, count = map(float, row[1:3])
            except ValueError:
                continue
            if length > 0 and math.isfinite(length) and math.isfinite(count):
                yield row[0], count / length


def tpm(args):
    paths = (files(args.source, ["*_TPM", "*_TPM.tsv"])
             if args.source.is_dir() else [args.source])
    for path in paths:
        sample = re.sub(r"(?:\.sort)?_TPM$", "", path.name.removesuffix(".tsv"))
        total = math.fsum(rate for _, rate in rates(path))
        # Retain the historical TMP spelling for downstream scripts.
        with output(args.dest / f"{sample}_TMP.tsv") as out:
            print("GeneID", f"{sample}_Reads_Length", f"{sample}_TPM", sep="\t", file=out)
            for gene, rate in rates(path):
                print(gene, rate, rate / total * 1e6 if total else 0, sep="\t", file=out)
        print(f"{sample}: sum of reads/length = {total}")


def metawrap(args):
    for path in files(args.source, ["**/*_bins/bin.*.fa"]):
        label = f"{path.parent.parent.name}_{path.parent.name}"
        copy_file(path, args.dest / (label + path.name[3:]))


def accession(name):
    parts = name.removeprefix(">").split("|")
    return parts[1] if len(parts) > 1 else parts[0]


def dedup(args):
    seen = set()
    with args.source.open(encoding="utf-8-sig") as inp, output(args.dest) as out:
        for line in inp:
            key = line.strip()
            if args.uniprot and key.startswith(">"):
                key = accession(key)
            if key not in seen:
                seen.add(key)
                out.write(line.rstrip("\n") + "\n")


# Consolidate the tabular BLAST results without relying on the order of
# directory listings. A sequence ID is only unique within its own bin.
def hits(args):
    labels = defaultdict(set)
    genes = "Permease fldL fldA fldI fldB fldC acdA etfB etfA 315 fldH".split()
    mapping = {f"EDU{i}.1": gene for i, gene in enumerate(genes, 39251)}
    for path in files(args.heads, ["*_headNames.tsv"]):
        label = path.name.removesuffix("_headNames.tsv")
        with path.open(encoding="utf-8-sig") as inp:
            for line in inp:
                if line.strip():
                    acc = accession(line.split()[0])
                    labels[acc].add(mapping.get(acc, label))

    taxonomy = {}
    if args.taxonomy:
        with args.taxonomy.open(encoding="utf-8-sig", newline="") as inp:
            for row in csv.DictReader(inp, delimiter="\t"):
                taxonomy[row["user_genome"]] = row["classification"]

    fields = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split()
    columns = ["ID", "Seq_ID", "headNames", "classification"] + fields
    with (output(args.dest / "all_hits.csv") as full,
          output(args.dest / "AllBins_ILA_LAA_result.csv") as selected,
          output(args.dest / "AllBins_ILA_LAA_SeqID.csv") as ids):
        all_rows, chosen, pairs = map(csv.writer, (full, selected, ids))
        all_rows.writerow(columns)
        chosen.writerow(columns)
        pairs.writerow(columns[:2])
        for path in files(args.source, ["*.tsv"]):
            sample = path.stem.removesuffix("_ILA_LA_prot_result")
            rows, present, sequences = [], set(), {}
            with path.open(encoding="utf-8-sig", newline="") as inp:
                for row in csv.reader(inp, delimiter="\t"):
                    if not row:
                        continue
                    if len(row) != len(fields):
                        raise ValueError(f"Expected 12 BLAST columns in {path}")
                    seq = row[0]
                    # The extraction list needs one pair per query, independent
                    # of how many subjects matched. Keep every hit in the report.
                    sequences[seq] = None
                    for name in sorted(labels.get(accession(row[1]), {""})):
                        present.add(name)
                        rows.append([sample, seq, name, taxonomy.get(sample, ""), *row])
            all_rows.writerows(rows)
            if set(args.require) <= present:
                chosen.writerows(rows)
                pairs.writerows((sample, seq) for seq in sequences)


# ENA downloads with optional Aspera and resumable HTTPS fallback.
FASP_PREFIX = "fasp.sra.ebi.ac.uk:"
FTP_HOST = "https://ftp.sra.ebi.ac.uk"

def setup_logging(logdir: Path):
    logdir.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    full_log = logdir / f"download_{stamp}.log"
    fail_log = logdir / f"failed_downloads_{stamp}.log"

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(full_log, encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
    )
    full_log.touch(exist_ok=True)
    fail_log.touch(exist_ok=True)
    return full_log, fail_log

def iter_tokens(txt_path: Path):
    with txt_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = re.sub(r"#.*$", "", line).strip()
            if not line:
                continue
            for tok in line.split():
                yield tok

def ascp_available(aspera_key: Path):
    return shutil.which("ascp") is not None and aspera_key.exists()

def run_ascp(remote: str, outdir: Path, aspera_key: Path, bwlimit: str, port: int, retries: int = 3) -> bool:
    """
    remote like: fasp.sra.ebi.ac.uk:/vol1/fastq/.../ERRxxx.fastq.gz
    Aspera syntax: ascp -QT -l 300m -P 33001 -k 1 -i KEY era-fasp@fasp.sra.ebi.ac.uk:/path outdir
    """
    host, path = remote.split(":", 1)
    src = f"era-fasp@{host}:{path}"
    cmd = [
        "ascp", "-QT", "-l", bwlimit, "-P", str(port), "-k", "1", "-i", str(aspera_key),
        src, str(outdir)
    ]
    for attempt in range(1, retries + 1):
        try:
            logging.info(f"[ascp] attempt {attempt}: {remote}")
            subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            return True
        except subprocess.CalledProcessError as e:
            logging.warning(f"[ascp] attempt {attempt} failed: {e}")
            time.sleep(2 * attempt)
    return False

def to_https(remote: str) -> str:
    assert remote.startswith(FASP_PREFIX), f"unexpected token: {remote}"
    path = remote.split(":", 1)[1]
    return f"{FTP_HOST}{path}"

def http_resume_download(url: str, target: Path, retries: int = 10, backoff: float = 3.0) -> bool:
    """
    Stream download with resume support using Range header. Writes to .part then renames.
    """
    part = target.with_suffix(target.suffix + ".part")
    part.parent.mkdir(parents=True, exist_ok=True)

    for attempt in range(1, retries + 1):
        try:
            existing = part.stat().st_size if part.exists() else 0
            headers = {}
            if existing > 0:
                headers["Range"] = f"bytes={existing}-"

            req = Request(url, headers=headers)
            with urlopen(req, timeout=60) as resp:
                # A server may ignore Range and send the full file with HTTP 200.
                # Appending that response would duplicate the existing prefix.
                mode = "ab" if existing > 0 and resp.status == 206 else "wb"
                with part.open(mode) as out:
                    chunk = resp.read(1024 * 1024)
                    while chunk:
                        out.write(chunk)
                        chunk = resp.read(1024 * 1024)

            # Publish only after the response has been consumed.
            if part.exists():
                part.rename(target)
            return target.exists() and target.stat().st_size > 0

        except (HTTPError, URLError, ConnectionError, TimeoutError) as e:
            logging.warning(f"[https] attempt {attempt} failed for {url}: {e}")
            time.sleep(backoff * attempt)
        except Exception as e:
            logging.warning(f"[https] attempt {attempt} unexpected error for {url}: {e}")
            time.sleep(backoff * attempt)

    return False

def ensure_nonempty(path: Path) -> bool:
    try:
        return path.exists() and path.stat().st_size > 0
    except Exception:
        return False

def configure_download(p):
    p.add_argument("txt", type=Path, help="Path to CGJ_Downloadlist.txt")
    p.add_argument("-o", "--outdir", type=Path, default=Path("downloads"), help="Output directory")
    p.add_argument("--logdir", type=Path, default=Path("logs"), help="Directory for logs")
    p.add_argument("--aspera-key", type=Path, default=Path.home() / ".aspera" / "connect" / "etc" / "asperaweb_id_dsa.openssh", help="Path to Aspera SSH key")
    p.add_argument("--aspera-port", type=int, default=33001, help="Aspera port")
    p.add_argument("--aspera-bwlimit", type=str, default="300m", help="Aspera bandwidth limit, e.g., 300m")


def download(args):

    full_log, fail_log = setup_logging(args.logdir)
    logging.info(f"Log file: {full_log}")
    logging.info(f"Failures will be recorded in: {fail_log}")

    args.outdir.mkdir(parents=True, exist_ok=True)

    use_ascp = ascp_available(args.aspera_key)
    if use_ascp:
        logging.info(f"ascp detected and key found at {args.aspera_key} — will try Aspera first.")
    else:
        logging.info("ascp not available or key missing — using HTTPS only.")

    failures = 0
    processed = 0
    for tok in iter_tokens(args.txt):
        if not tok.startswith(FASP_PREFIX):
            logging.warning(f"Skipping unrecognized token: {tok}")
            continue

        processed += 1
        base = Path(tok.split(":", 1)[1]).name
        target = args.outdir / base

        if ensure_nonempty(target):
            logging.info(f"SKIP (exists): {target.name}")
            continue

        logging.info(f"START: {tok} -> {target}")

        ok = False
        if use_ascp:
            ok = run_ascp(tok, args.outdir, args.aspera_key, args.aspera_bwlimit, args.aspera_port)
            if ok and not ensure_nonempty(target):
                logging.warning("Aspera reported success but file not found/empty; falling back to HTTPS.")
                ok = False

        if not ok:
            url = to_https(tok)
            ok = http_resume_download(url, target)

        if ok and ensure_nonempty(target):
            size = target.stat().st_size
            logging.info(f"DONE: {target.name} (size: {size})")
        else:
            failures += 1
            reason = "ascp_and_https_failed" if use_ascp else "https_failed"
            logging.error(f"FAILED: {tok} ({reason})")
            with open(fail_log, "a", encoding="utf-8") as fl:
                fl.write(f"{tok}\t{reason}\n")

    logging.info(f"All done. Processed: {processed}, Failures: {failures}.")
    logging.info(f"Full log: {full_log}")
    logging.info(f"Failures: {fail_log}")
    return int(bool(failures) or processed == 0)


# NCBI assembly reports are fetched in batches and written in input order.
API_BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"
ACCESSION_PATTERN = re.compile(r"\b(?:GCF|GCA)_\d+\.\d+\b", re.IGNORECASE)
DEFAULT_BATCH_SIZE = 50

OUTPUT_FIELDS = [
    "Assembly_accession",
    "Organism_name",
    "Genome_size_bp",
    "Number_of_scaffolds",
    "Scaffold_N50_bp",
    "Contig_N50_bp",
    "GC_percent",
    "Genome_coverage",
    "Assembly_level",
    "Query_status",
]


def configure_stats(parser):
    parser.add_argument(
        "accessions",
        nargs="*",
        help="One or more versioned NCBI assembly accessions (GCF_ or GCA_).",
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        help=(
            "Text, CSV, or TSV file containing assembly accessions. Headers and "
            "other text are ignored."
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        default="assembly_statistics.csv",
        help="Output .csv/.tsv file, or '-' for standard output (default: %(default)s).",
    )
    parser.add_argument(
        "--api-key",
        default=os.environ.get("NCBI_API_KEY"),
        help="Optional NCBI API key (or set the NCBI_API_KEY environment variable).",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=DEFAULT_BATCH_SIZE,
        help="Accessions requested per API call (default: %(default)s).",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=30.0,
        help="HTTP timeout in seconds for each API call (default: %(default)s).",
    )
    parser.add_argument(
        "--missing",
        default="NA",
        help="Text used for unavailable values (default: %(default)s).",
    )


def unique_in_order(values: Iterable[str]) -> list[str]:
    """Return upper-case, de-duplicated accessions while retaining input order."""
    seen: set[str] = set()
    result: list[str] = []
    for value in values:
        accession = value.upper()
        if accession not in seen:
            seen.add(accession)
            result.append(accession)
    return result


def accessions_from_text(text: str) -> list[str]:
    return unique_in_order(match.group(0) for match in ACCESSION_PATTERN.finditer(text))


def collect_accessions(args: argparse.Namespace) -> list[str]:
    values: list[str] = []

    for item in args.accessions:
        matches = accessions_from_text(item)
        if not matches:
            raise ValueError(
                f"Invalid assembly accession {item!r}; expected, for example, "
                "GCF_910573905.1"
            )
        values.extend(matches)

    if args.input is not None:
        try:
            text = args.input.read_text(encoding="utf-8-sig")
        except OSError as exc:
            raise OSError(f"Could not read input file {args.input}: {exc}") from exc
        file_accessions = accessions_from_text(text)
        if not file_accessions:
            raise ValueError(f"No versioned GCF_/GCA_ accessions found in {args.input}")
        values.extend(file_accessions)

    if not values:
        raise ValueError("Supply an assembly accession or an input file with -i")

    return unique_in_order(values)


def chunks(values: list[str], size: int) -> Iterable[list[str]]:
    for start in range(0, len(values), size):
        yield values[start : start + size]


def request_json(
    url: str,
    *,
    api_key: str | None,
    timeout: float,
    max_attempts: int = 4,
) -> dict[str, Any]:
    headers = {
        "Accept": "application/json",
        "User-Agent": "ncbi-assembly-statistics-python/1.0",
    }
    if api_key:
        headers["api-key"] = api_key

    for attempt in range(1, max_attempts + 1):
        request = Request(url, headers=headers)
        try:
            with urlopen(request, timeout=timeout) as response:
                return json.load(response)
        except HTTPError as exc:
            retryable = exc.code == 429 or 500 <= exc.code < 600
            if not retryable or attempt == max_attempts:
                detail = exc.read().decode("utf-8", "replace")[:500]
                raise RuntimeError(
                    f"NCBI API returned HTTP {exc.code}: {detail or exc.reason}"
                ) from exc
        except (URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt == max_attempts:
                raise RuntimeError(f"Could not obtain a valid NCBI response: {exc}") from exc

        # Short exponential backoff for transient rate-limit/server/network errors.
        time.sleep(2 ** (attempt - 1))

    raise AssertionError("unreachable")


def fetch_reports(
    accessions: list[str],
    *,
    api_key: str | None,
    timeout: float,
    batch_size: int,
) -> dict[str, dict[str, Any]]:
    """Fetch reports and map them by both returned and current accession."""
    reports_by_accession: dict[str, dict[str, Any]] = {}

    for batch_number, batch in enumerate(chunks(accessions, batch_size), start=1):
        joined = quote(",".join(batch), safe=",._-")
        url = f"{API_BASE}/genome/accession/{joined}/dataset_report?page_size=1000"
        payload = request_json(url, api_key=api_key, timeout=timeout)

        reports = payload.get("reports", [])
        if not isinstance(reports, list):
            raise RuntimeError("Unexpected NCBI response: 'reports' is not a list")

        for report in reports:
            if not isinstance(report, dict):
                continue
            for key in ("accession", "current_accession"):
                accession = report.get(key)
                if accession:
                    reports_by_accession[str(accession).upper()] = report

        print(
            f"Retrieved NCBI batch {batch_number}: {len(reports)} record(s)",
            file=sys.stderr,
        )

    return reports_by_accession


def nested_dict(parent: dict[str, Any], *names: str) -> dict[str, Any]:
    for name in names:
        value = parent.get(name)
        if isinstance(value, dict):
            return value
    return {}


def first_value(mapping: dict[str, Any], *names: str) -> Any:
    for name in names:
        if name in mapping and mapping[name] is not None:
            return mapping[name]
    return None


def report_to_row(
    requested_accession: str,
    report: dict[str, Any] | None,
    missing: str,
) -> dict[str, Any]:
    if report is None:
        return {
            field: (requested_accession if field == "Assembly_accession" else missing)
            for field in OUTPUT_FIELDS
        } | {"Query_status": "not_found"}

    organism = nested_dict(report, "organism")
    info = nested_dict(report, "assembly_info", "assemblyInfo")
    stats = nested_dict(report, "assembly_stats", "assemblyStats")

    raw_values = {
        "Assembly_accession": first_value(report, "accession", "current_accession"),
        "Organism_name": first_value(organism, "organism_name", "organismName"),
        "Genome_size_bp": first_value(
            stats, "total_sequence_length", "totalSequenceLength"
        ),
        "Number_of_scaffolds": first_value(
            stats, "number_of_scaffolds", "numberOfScaffolds"
        ),
        "Scaffold_N50_bp": first_value(stats, "scaffold_n50", "scaffoldN50"),
        "Contig_N50_bp": first_value(stats, "contig_n50", "contigN50"),
        "GC_percent": first_value(stats, "gc_percent", "gcPercent"),
        "Genome_coverage": first_value(stats, "genome_coverage", "genomeCoverage"),
        "Assembly_level": first_value(info, "assembly_level", "assemblyLevel"),
        "Query_status": "found",
    }
    return {
        field: missing if raw_values.get(field) is None else raw_values[field]
        for field in OUTPUT_FIELDS
    }


def delimiter_for_output(output: str) -> str:
    if output != "-" and Path(output).suffix.lower() in {".tsv", ".tab"}:
        return "\t"
    return ","


def write_rows(rows: list[dict[str, Any]], output: str) -> None:
    delimiter = delimiter_for_output(output)
    if output == "-":
        writer = csv.DictWriter(sys.stdout, fieldnames=OUTPUT_FIELDS, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)
        return

    output_path = Path(output)
    try:
        with output_path.open("x", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, delimiter=delimiter)
            writer.writeheader()
            writer.writerows(rows)
    except OSError as exc:
        raise OSError(f"Could not write output file {output_path}: {exc}") from exc


def stats(args) -> int:
    if args.batch_size < 1 or args.batch_size > 100:
        raise ValueError("--batch-size must be between 1 and 100")
    if args.timeout <= 0:
        raise ValueError("--timeout must be greater than 0")
    try:
        accessions = collect_accessions(args)
        reports = fetch_reports(
            accessions,
            api_key=args.api_key,
            timeout=args.timeout,
            batch_size=args.batch_size,
        )
        rows = [
            report_to_row(accession, reports.get(accession), args.missing)
            for accession in accessions
        ]
        write_rows(rows, args.output)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    found = sum(row["Query_status"] == "found" for row in rows)
    destination = "standard output" if args.output == "-" else args.output
    print(
        f"Finished: {found}/{len(rows)} assemblies found; results written to {destination}",
        file=sys.stderr,
    )
    return 0 if found == len(rows) else 2


def reference(args):
    if not args.name:
        if args.save:
            raise ValueError("Specify a reference name to save")
        for name, (summary, _) in REFERENCES.items():
            print(f"{name:46} {summary}")
        return
    if args.name not in REFERENCES:
        raise ValueError("Unknown reference. Run 'reference' to list available names.")
    _, body = REFERENCES[args.name]
    if args.save:
        with output(args.save) as out:
            out.write(body)
    else:
        if hasattr(sys.stdout, "reconfigure"):
            sys.stdout.reconfigure(encoding="utf-8")
        print(body, end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    def command(name, handler, description):
        sub = commands.add_parser(name, help=description, description=description)
        sub.set_defaults(handler=handler)
        return sub

    def local(name, handler, description, src, dest):
        sub = command(name, handler, description)
        sub.add_argument("source", type=Path, help=src)
        sub.add_argument("dest", type=Path, help=dest)
        return sub

    folder = "Output directory"
    configure_download(command("download", download, "Download ENA files using Aspera or HTTPS"))
    configure_stats(command("stats", stats, "Fetch NCBI assembly statistics"))
    sub = command("verify", verify, "Check FASTQ files against MD5 sidecars or an ENA report")
    sub.add_argument("source", type=Path, help="Directory of compressed reads")
    sub.add_argument("--report", type=Path, help="ENA TSV with run_accession and fastq_md5")
    local("reads", read_pairs, "Copy reads with _R1/_R2 renamed to _1/_2", "Read directory", folder)
    local("metawrap", metawrap, "Copy bin.*.fa with sample and binner prefixes", "Tree of sample/*_bins directories", folder)
    local("map", contig_map, "Write contig-to-bin assignments", "Directory of .fa bins", "Output TSV")
    sub = local("prefix", prefix, "Prefix DAS Tool files and k<number>_ headers", "FASTA directory", folder)
    mode = sub.add_mutually_exclusive_group()
    mode.add_argument("--sample", help="Override the sample inferred from the folder name")
    mode.add_argument("--by-file", action="store_true", help="Prefix every header with the file stem and keep filenames")
    sub = local("checkm", checkm, "Filter CheckM quality rows", "CheckM TSV", "Output TSV or filename list")
    sub.add_argument("--completeness", type=float, default=70, help="Minimum (default 70)")
    sub.add_argument("--contamination", type=float, default=10, help="Maximum (default 10)")
    sub.add_argument("--list-only", action="store_true", help="Write filenames for collect --names")
    sub = local("collect", collect, "Copy selected bins or gather all .fa files", "Source directory", folder)
    sub.add_argument("--names", type=Path, help="List of filenames in source, one per line")
    sub = local("dedup", dedup, "Keep first occurrence of each trimmed line", "Text file", "New text file")
    sub.add_argument("--uniprot", action="store_true", help="Compare UniProt headers by accession")
    sub = local("hits", hits, "Merge BLAST tables and select bins by annotation", "Directory of 12-column TSV files", folder)
    sub.add_argument("--heads", type=Path, required=True, help="Directory of *_headNames.tsv files")
    sub.add_argument("--taxonomy", type=Path, help="GTDB-Tk summary TSV")
    sub.add_argument("--require", nargs="+", default=["fldI", "FldB_FldC", "fldH"], help="Required labels (default fldI FldB_FldC fldH)")
    sub = local("extract", extract, "Select FASTA records by exact ID", "FASTA file or directory", "New FASTA file")
    sub.add_argument("--ids", type=Path, required=True, help="ID list, CSV or TSV. Directory mode needs ID and Seq_ID")
    sub.add_argument("--column", help="Sequence column (auto: Seq_ID, query, #query, ID)")
    sub.add_argument("--extension", choices=[pattern[1:] for pattern in FASTA], default=".fna", help="Directory input suffix (default .fna)")
    sub.add_argument("--uniprot", action="store_true", help="Match UniProt accessions from header lists")
    local("tpm", tpm, "Normalize idxstats counts per sample", "Single file or folder of *_TPM[.tsv] files", folder)
    sub = command("reference", reference, "List or display project-specific scripts and notes without executing them")
    sub.add_argument("name", nargs="?", help="Reference name")
    sub.add_argument("--save", type=Path, help="Save a copy for editing")
    args = parser.parse_args()
    try:
        return args.handler(args)
    except (OSError, ValueError, KeyError, IndexError, csv.Error) as exc:
        parser.error(f"{args.command}: {exc}")


# Project references are inert text. The source notebook mixes languages,
# scheduler directives, shell fragments and manual steps. Review paths and
# commands before reusing an excerpt. The CLI never submits a cluster job.
REFERENCES = {
    # MAGs步骤-2025.sh (line 1)
    "setup": ("Environment and input preparation", r"""# 使用服务器上面singularity去按照难以安装的软件教程，以宏病毒组genomad为例
0. 事实上以下步骤你也的先把docker镜像下载到本地，才能继续步骤1
1. 本地docker 部署目标软件的镜像
docker save -o D:/genomad.tar antoniopcamargo/genomad:latest
2. 将镜像文件传到服务器上面
3. 在服务器上面使用singularity导入镜像文件，需要salloc进入操作节点
进入操作节点后
load module singularity
4. 导入镜像文件
singularity build genomad.sif docker-archive://genomad.tar
4. 运行测试
singularity run --cleanenv --containall genomad.sif --version
5. 最终运行实列测试，注意这里是是singularity环境，不能直接用shell里面的绝对地址！
singularity run \
    --cleanenv \
    --containall \
    --bind "$PWD":/work \
    --bind /home/u2015038/Data_base/genomad/genomad_db:/database:ro \
    /home/u2015038/containers/genomad/genomad.sif \
    end-to-end \
    --cleanup \
    --threads 16 \
    /work/scaffolds.fasta \
    /work/out \
    /database
### MAGs步骤
# 对比公司给的MD5（放在文件中的）和自己计算的MD5，确保文件完整性
# compareMD5values-20261206.sh
for file in *.fq.gz
do
    md5_file="${file}.md5"

    if [ ! -f "$md5_file" ]; then
        echo "$file: MD5 file missing"
        continue
    fi

    expected=$(awk 'NR==1 {print $1}' "$md5_file")
    actual=$(md5sum "$file" | awk '{print $1}')

    if [ "$expected" = "$actual" ]; then
        echo "$file: OK"
    else
        echo "$file: FAILED"
    fi
done
###
###
"""),
    # MAGs步骤-2025.sh (line 49)
    "qc": ("Quality checks and host filtering", r"""### 0. fastqc质量控制
conda activate metawrap-env
fastqc -t 24 -o /home/u2015038/CGJ_CohortAnalysis/PRJEB12449_VogtmannE_2016/ERR1293532 /home/u2015038/CGJ_CohortAnalysis/PRJEB6070_ZellerG_2014/*fastq.gz
### 0. fastqc质量控制，这里是去宿主步骤，使用singularity运行kneaddata，去除宿主基因组的reads，输出干净的reads,即`.raw_kneaddata_paired_*.fastq

#!/bin/bash
#SBATCH --job-name=Knead_multi
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --error=/home/u2015038/TMP/Knead_multi_%j.err.log
#SBATCH --output=/home/u2015038/TMP/Knead_multi_%j.out.log

set -euo pipefail

module load singularity

# ============================================================
# Paths
# ============================================================

WORKDIR=/home/u2015038/ViralMetagenomics
RAWDIR="${WORKDIR}/Rawdata"

DBDIR=/home/u2015038/Data_base/KneaddataDB/Human
REFERENCE_DB=/db/hg_39

SIF=/home/u2015038/containers/singularity_cache/kneaddata_0.12.4.sif

JAVA_DIR=/home/u2015038/containers/knead/java17
TRIMMOMATIC_DIR=/home/u2015038/containers/knead/Trimmomatic-0.39

# ============================================================
# Resources
# ============================================================

THREADS=${SLURM_CPUS_PER_TASK:-4}
MAX_MEMORY=16g

export SINGULARITYENV_MALLOC_ARENA_MAX=2

# ============================================================
# Check required paths
# ============================================================

for DIR in "${RAWDIR}" "${DBDIR}" "${JAVA_DIR}" "${TRIMMOMATIC_DIR}"; do

    if [[ ! -d "${DIR}" ]]; then
        echo "ERROR: Directory not found: ${DIR}"
        exit 1
    fi

done

if [[ ! -f "${SIF}" ]]; then
    echo "ERROR: Singularity image not found: ${SIF}"
    exit 1
fi

# ============================================================
# Check Bowtie2 reference database
# ============================================================

DB_PREFIX="${DBDIR}/${REFERENCE_DB##*/}"

if [[ ! -f "${DB_PREFIX}.1.bt2" && \
      ! -f "${DB_PREFIX}.1.bt2l" ]]; then

    echo "ERROR: Bowtie2 reference database not found."
    echo "Expected database prefix: ${DB_PREFIX}"

    exit 1
fi

# ============================================================
# Automatically detect samples
# ============================================================

shopt -s nullglob

SAMPLES=()

for FILE in "${RAWDIR}"/*_1.fastq.gz; do

    SAMPLE=$(basename "${FILE}" _1.fastq.gz)

    SAMPLES+=("${SAMPLE}")

done

if [[ ${#SAMPLES[@]} -eq 0 ]]; then

    echo "ERROR: No R1 FASTQ files found."
    echo "Expected filename pattern: *_1.fastq.gz"
    echo "Input directory: ${RAWDIR}"

    exit 1
fi

# ============================================================
# Summary counters
# ============================================================

TOTAL=${#SAMPLES[@]}
SUCCESS=0
FAILED=0
SKIPPED=0
MISSING=0

echo "============================================================"
echo "Total samples: ${TOTAL}"
echo "THREADS: ${THREADS}"
echo "MAX_MEMORY: ${MAX_MEMORY}"
echo "REFERENCE_DB: ${REFERENCE_DB}"
echo "============================================================"

printf '%s\n' "${SAMPLES[@]}"

# ============================================================
# Process samples
# ============================================================

for SAMPLE in "${SAMPLES[@]}"; do

    echo ""
    echo "============================================================"
    echo "Starting sample: ${SAMPLE}"
    echo "Start time: $(date)"
    echo "============================================================"

    R1="${RAWDIR}/${SAMPLE}_1.fastq.gz"
    R2="${RAWDIR}/${SAMPLE}_2.fastq.gz"

    OUTDIR="${WORKDIR}/kneaddata/${SAMPLE}"

    # ========================================================
    # Check input files
    # ========================================================

    if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then

        echo "ERROR: Missing or empty paired-end input files."
        echo "R1: ${R1}"
        echo "R2: ${R2}"

        MISSING=$((MISSING + 1))

        continue
    fi

    mkdir -p "${OUTDIR}"

    # ========================================================
    # Expected final output files
    # ========================================================

    FINAL_R1="${OUTDIR}/${SAMPLE}_kneaddata_paired_1.fastq"
    FINAL_R2="${OUTDIR}/${SAMPLE}_kneaddata_paired_2.fastq"

    # ========================================================
    # Skip previously completed samples
    # ========================================================

    if [[ -f "${OUTDIR}/.completed" && \
          -s "${FINAL_R1}" && \
          -s "${FINAL_R2}" ]]; then

        echo "Sample already completed: ${SAMPLE}"

        SKIPPED=$((SKIPPED + 1))

        continue
    fi

    # Remove stale completion marker
    rm -f "${OUTDIR}/.completed"

    echo "R1: ${R1}"
    echo "R2: ${R2}"
    echo "Output: ${OUTDIR}"

    # ========================================================
    # Run KneadData
    # ========================================================

    if singularity exec \
        --cleanenv \
        --bind "${WORKDIR}:/work" \
        --bind "${DBDIR}:/db:ro" \
        --bind "${JAVA_DIR}:/opt/java17:ro" \
        --bind "${TRIMMOMATIC_DIR}:/opt/trimmomatic39:ro" \
        --pwd /work \
        "${SIF}" \
        bash -c '
            set -euo pipefail

            export JAVA_HOME=/opt/java17
            export PATH=/opt/java17/bin:$PATH

            echo "=============================================="
            echo "Java being used:"
            which java
            java -version

            echo "Trimmomatic directory:"
            ls -lh /opt/trimmomatic39

            echo "Starting KneadData"
            echo "=============================================="

            exec kneaddata "$@"
        ' bash \
        --input1 "/work/Rawdata/${SAMPLE}_1.fastq.gz" \
        --input2 "/work/Rawdata/${SAMPLE}_2.fastq.gz" \
        --reference-db "${REFERENCE_DB}" \
        --output "/work/kneaddata/${SAMPLE}" \
        --output-prefix "${SAMPLE}_kneaddata" \
        --trimmomatic /opt/trimmomatic39 \
        --threads "${THREADS}" \
        --bowtie2-options="--very-sensitive --dovetail" \
        --reorder \
        --max-memory "${MAX_MEMORY}" \
        > "${OUTDIR}/${SAMPLE}_run.log" 2>&1

    then

        echo "KneadData finished: ${SAMPLE}"

    else

        echo "ERROR: KneadData failed for ${SAMPLE}"
        echo "Check log: ${OUTDIR}/${SAMPLE}_run.log"
        echo "Keeping intermediate files."

        FAILED=$((FAILED + 1))

        continue

    fi

    # ========================================================
    # Check final paired FASTQ files
    # ========================================================

    if [[ ! -s "${FINAL_R1}" || ! -s "${FINAL_R2}" ]]; then

        echo "ERROR: Final paired FASTQ files missing or empty."
        echo "Intermediate files will NOT be deleted."

        FAILED=$((FAILED + 1))

        continue
    fi

    echo "Final paired FASTQ files:"

    ls -lh "${FINAL_R1}" "${FINAL_R2}"

    # ========================================================
    # Mark sample as completed
    # ========================================================

    touch "${OUTDIR}/.completed"

    SUCCESS=$((SUCCESS + 1))

    echo "Successfully completed: ${SAMPLE}"
    echo "End time: $(date)"

done

# ============================================================
# Final summary
# ============================================================

echo ""
echo "============================================================"
echo "KneadData processing summary"
echo "============================================================"
echo "Total samples:        ${TOTAL}"
echo "Successful samples:   ${SUCCESS}"
echo "Failed samples:       ${FAILED}"
echo "Previously completed: ${SKIPPED}"
echo "Missing input files:  ${MISSING}"
echo "Finish time:          $(date)"
echo "============================================================"

if [[ ${FAILED} -gt 0 || ${MISSING} -gt 0 ]]; then

    echo "WARNING: Review failed samples or missing input files."

    exit 1

fi

echo "All detected samples processed successfully or previously completed."

exit 0
"""),
    # MAGs步骤-2025.sh (line 354)
    "assembly": ("Assembly and scaffold staging", r"""### 1. megahit组装Contigs
sbatch XXX.job
#!/bin/bash
#SBATCH --job-name=PRJDB4176
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --error=/home/u2015038/TMP/PRJDB4176_%j.err.log
#SBATCH --output=/home/u2015038/TMP/PRJDB4176_%j.out.log

source ~/.bashrc

# Keep strictness, but do NOT exit on error
set -uo pipefail
shopt -s nullglob

IN_DIR="/home/u2015038/CGJ_CohortAnalysis/PRJDB4176"
OUT_BASE="/home/u2015038/CGJ_CohortAnalysis/megahit/PRJDB4176"
mkdir -p "$OUT_BASE"

MASTER_LOG="${OUT_BASE}/megahit_master.log"
ERROR_LOG="${OUT_BASE}/megahit_errors.log"

echo "===== [START] $(date) | SLURM_JOB_ID=${SLURM_JOB_ID:-NA} =====" >> "$MASTER_LOG"
echo "===== [START] $(date) | SLURM_JOB_ID=${SLURM_JOB_ID:-NA} =====" >> "$ERROR_LOG"

THREADS="${SLURM_CPUS_PER_TASK:-24}"

# Loop over directories like DRRxxxxxx
for sample_dir in "$IN_DIR"/DRR*; do
  i="$(basename "$sample_dir")"

  # If it's not a directory, skip
  [[ -d "$sample_dir" ]] || continue

  R1="${IN_DIR}/${i}/${i}_1.fastq.gz"
  R2="${IN_DIR}/${i}/${i}_2.fastq.gz"

  OUT_DIR="${OUT_BASE}/${i}"
  PREFIX="PRJDB4176_${i}"
  SAMPLE_LOG="${OUT_BASE}/${PREFIX}.log"

  # Check input files exist and not empty
  if [[ ! -s "$R1" || ! -s "$R2" ]]; then
    echo "[WARN] $(date) Missing reads for $i, skip" | tee -a "$MASTER_LOG" >> "$ERROR_LOG"
    continue
  fi

  # MEGAHIT creates output directory itself
  if [[ -e "$OUT_DIR" ]]; then
    echo "[INFO] $(date) Output exists ($OUT_DIR). Skipping $i." | tee -a "$MASTER_LOG"
    continue
  fi

  echo "[INFO] $(date) Running MEGAHIT for $i -> $OUT_DIR (threads=$THREADS)" | tee -a "$MASTER_LOG"

  # Run megahit (do not crash the whole script if it fails)
  megahit \
    -1 "$R1" -2 "$R2" \
    -o "$OUT_DIR" \
    -t "$THREADS" \
    -m 0.8 \
    --out-prefix "$PREFIX" \
    --min-contig-len 1500 \
    > "$SAMPLE_LOG" 2>&1

  exit_code=$?

  if [[ $exit_code -ne 0 ]]; then
    echo "[ERROR] $(date) MEGAHIT failed for $i (exit=$exit_code). See: $SAMPLE_LOG" \
      | tee -a "$MASTER_LOG" >> "$ERROR_LOG"

    # Optional: clean partial outputs if you want rerun cleanly
    # rm -rf "$OUT_DIR"
    continue
  fi

  echo "[INFO] $(date) Done $i" | tee -a "$MASTER_LOG"
done

echo "===== [END] $(date) =====" >> "$MASTER_LOG"
echo "===== [END] $(date) =====" >> "$ERROR_LOG"

# 之前版本

for i in $(ls /home/u2015038/CGJ_CohortAnalysis/PRJEB27928_WirbelJ_2018)
do
  megahit -1 /home/u2015038/CGJ_CohortAnalysis/PRJEB27928_WirbelJ_2018/${i}/${i}_1.fastq.gz -2 /home/u2015038/CGJ_CohortAnalysis/PRJEB27928_WirbelJ_2018/${i}/${i}_2.fastq.gz \
    -o /home/u2015038/CGJ_CohortAnalysis/megahit/PRJEB27928_WirbelJ_2018/${i} \
    -t 24 -m 0.9 --out-prefix WirbelJ2018_${i} --min-contig-len 1500
done
# 终于把SPAdes用singularity跑起来了
# 但是需要注意的是，SPAdes需要指控后，R1和R2 reads数相等的才行，也就是强制你fastQC+trimmomatic先把reads处理好
# SPAdes最终结果取用scaffolds.fasta

#!/bin/bash

#SBATCH --job-name=metaSPAdesViral
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --error=/home/u2015038/TMP/metaSPAdesViral_%J.err.log
#SBATCH --output=/home/u2015038/TMP/metaSPAdesViral_%J.out.log

set -euo pipefail

module load singularity

# ============================================================
# Paths
# ============================================================

WORKDIR=/home/u2015038/ViralMetagenomics
KNEADDIR="${WORKDIR}/kneaddata"
OUTBASE="${WORKDIR}/Spades"

SPADES_SIF=/home/u2015038/containers/spades/spades_4.3.0.sif

THREADS=${SLURM_CPUS_PER_TASK:-16}
MEM_GB=60

mkdir -p "${OUTBASE}"

# ============================================================
# Check input directory and container
# ============================================================

if [[ ! -d "${KNEADDIR}" ]]; then
    echo "ERROR: Input directory does not exist:"
    echo "${KNEADDIR}"
    exit 1
fi

if [[ ! -f "${SPADES_SIF}" ]]; then
    echo "ERROR: SPAdes container does not exist:"
    echo "${SPADES_SIF}"
    exit 1
fi

# ============================================================
# Initialize counters
# ============================================================

TOTAL=0
SUCCESS=0
SKIPPED=0
FAILED=0

# ============================================================
# Automatically detect samples and run metaSPAdes
# ============================================================

for SAMPLE_DIR in "${KNEADDIR}"/*/; do

    [[ -d "${SAMPLE_DIR}" ]] || continue

    SAMPLE=$(basename "${SAMPLE_DIR}")

    TOTAL=$((TOTAL + 1))

    echo ""
    echo "============================================================"
    echo "Processing sample: ${SAMPLE}"
    echo "============================================================"

    R1="${SAMPLE_DIR%/}/${SAMPLE}_kneaddata_paired_1.fastq"
    R2="${SAMPLE_DIR%/}/${SAMPLE}_kneaddata_paired_2.fastq"

    OUTDIR="${OUTBASE}/${SAMPLE}"

    # --------------------------------------------------------
    # Check input FASTQ files
    # --------------------------------------------------------

    if [[ ! -s "${R1}" ]]; then
        echo "ERROR: R1 not found or empty:"
        echo "${R1}"
        echo "Skipping ${SAMPLE}"

        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    if [[ ! -s "${R2}" ]]; then
        echo "ERROR: R2 not found or empty:"
        echo "${R2}"
        echo "Skipping ${SAMPLE}"

        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    # --------------------------------------------------------
    # Skip already completed samples
    # --------------------------------------------------------

    if [[ -s "${OUTDIR}/scaffolds.fasta" && \
          -s "${OUTDIR}/contigs.fasta" ]]; then

        echo "Assembly files already exist:"
        echo "${OUTDIR}/scaffolds.fasta"
        echo "${OUTDIR}/contigs.fasta"
        echo "Skipping completed sample ${SAMPLE}"

        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    # --------------------------------------------------------
    # Remove incomplete output directory if present
    # --------------------------------------------------------

    if [[ -d "${OUTDIR}" ]]; then
        echo "WARNING: incomplete output directory exists:"
        echo "${OUTDIR}"
        echo "Removing it before rerunning..."

        rm -rf -- "${OUTDIR}"
    fi

    echo "R1: ${R1}"
    echo "R2: ${R2}"
    echo "OUTDIR: ${OUTDIR}"
    echo "THREADS: ${THREADS}"
    echo "MEMORY limit for SPAdes: ${MEM_GB} GB"

    # --------------------------------------------------------
    # Run metaSPAdes
    # --------------------------------------------------------

    if singularity exec \
        --bind "${WORKDIR}:${WORKDIR}" \
        "${SPADES_SIF}" \
        metaspades.py \
            -k 21,33,55,77 \
            -1 "${R1}" \
            -2 "${R2}" \
            -o "${OUTDIR}" \
            --only-assembler \
            -t "${THREADS}" \
            -m "${MEM_GB}"
    then
        echo ""

        if [[ -s "${OUTDIR}/scaffolds.fasta" && \
              -s "${OUTDIR}/contigs.fasta" ]]; then

            echo "SUCCESS: ${SAMPLE}"
            echo "Assembly files:"

            ls -lh "${OUTDIR}/scaffolds.fasta" \
                   "${OUTDIR}/contigs.fasta"

            SUCCESS=$((SUCCESS + 1))

        else
            echo "ERROR: Expected assembly files are missing."
            FAILED=$((FAILED + 1))
        fi

    else
        echo ""
        echo "ERROR: metaSPAdes failed for ${SAMPLE}"
        echo "Continuing with next sample..."

        FAILED=$((FAILED + 1))
        continue
    fi

done

# ============================================================
# Final summary
# ============================================================

echo ""
echo "============================================================"
echo "metaSPAdes assembly summary"
echo "============================================================"
echo "Total detected samples : ${TOTAL}"
echo "Successfully assembled : ${SUCCESS}"
echo "Skipped samples        : ${SKIPPED}"
echo "Failed samples         : ${FAILED}"
echo "Output directory       : ${OUTBASE}"
echo "============================================================"

if [[ "${TOTAL}" -eq 0 || "${FAILED}" -gt 0 ]]; then
    exit 1
fi

# ================================================================
# 这里防止metawrap binning的时候找不到scaffolds.fasta文件，统一把每个样本的scaffolds.fasta文件复制到一个新的文件夹scaffolds里面，并改名为scaffolds.fa
# 必须这么干，不然卡metabat2 binning. 20260913
# ================================================================
for i in /home/u2015038/ViralMetagenomics/Spades/*; do
    mkdir -p "${i}/scaffolds"
    cp "${i}/scaffolds.fasta" "${i}/scaffolds/scaffolds.fa"
done

###### 2. metawrap进行Binning
"""),
    # MAGs步骤-2025.sh (line 657)
    "binning": ("MetaWRAP jobs and storage management", r"""# 新版本的metawrap运行策略，主要目的为节约空间,单次解压要用的，用完之后自动删除

#!/bin/bash
#SBATCH --job-name=LDBinning
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --error=/home/u2015038/TMP/LDBinning_%j.err.log
#SBATCH --output=/home/u2015038/TMP/LDBinning_%j.out.log

set -eo pipefail

source /home/u2015038/ENTER/etc/profile.d/conda.sh
conda activate metawrap-env

BASE=/home/u2015038

PRJDIR=${BASE}/CGJ_CohortAnalysis/LiuDan_BA/kneaddata
SPADES=${BASE}/CGJ_CohortAnalysis/LiuDan_BA/Spades
OUTBASE=${BASE}/CGJ_CohortAnalysis/LiuDan_BA/LDBinning

# SLURM threads
THREADS=${SLURM_CPUS_PER_TASK:-12}

# Temporary working directory
WORKDIR=${BASE}/mw_work_LD_${SLURM_JOB_ID}

mkdir -p "$WORKDIR" "$OUTBASE"

echo "WORKDIR=$WORKDIR"
echo "Threads=$THREADS"
echo "Job ID=${SLURM_JOB_ID}"

# Loop through sample directories in Spades
for sample_dir in "$SPADES"/*/; do

    # Remove trailing "/" and obtain sample name
    i=$(basename "$sample_dir")

    IN1="$PRJDIR/$i/${i}.R1.raw_kneaddata_paired_1.fastq.gz"
    IN2="$PRJDIR/$i/${i}.R1.raw_kneaddata_paired_2.fastq.gz"

    ASSEMBLY="$SPADES/$i/scaffolds/scaffolds.fa"
    OUTDIR="$OUTBASE/$i"

    echo
    echo "========================================"
    echo "Processing sample: $i"
    echo "========================================"

    # Sanity checks
    if [[ ! -s "$IN1" ]]; then
        echo "ERROR: IN1 not found or empty:"
        echo "$IN1"
        continue
    fi

    if [[ ! -s "$IN2" ]]; then
        echo "ERROR: IN2 not found or empty:"
        echo "$IN2"
        continue
    fi

    if [[ ! -s "$ASSEMBLY" ]]; then
        echo "ERROR: ASSEMBLY not found or empty:"
        echo "$ASSEMBLY"
        continue
    fi

    mkdir -p "$OUTDIR"

    R1="$WORKDIR/${i}_1.fastq"
    R2="$WORKDIR/${i}_2.fastq"

    # Decompress reads
    if command -v pigz >/dev/null 2>&1; then
        echo "Using pigz to decompress reads"

        pigz -dc "$IN1" > "$R1"
        pigz -dc "$IN2" > "$R2"

    else
        echo "Using gunzip to decompress reads"

        gunzip -c "$IN1" > "$R1"
        gunzip -c "$IN2" > "$R2"
    fi

    # Check decompressed FASTQ files
    if [[ ! -s "$R1" ]]; then
        echo "ERROR: Decompressed R1 is empty:"
        echo "$R1"
        rm -f "$R1" "$R2"
        continue
    fi

    if [[ ! -s "$R2" ]]; then
        echo "ERROR: Decompressed R2 is empty:"
        echo "$R2"
        rm -f "$R1" "$R2"
        continue
    fi

    ls -lh "$R1" "$R2" "$ASSEMBLY"

    echo "Starting MetaWRAP binning for $i"

    metawrap binning \
        -o "$OUTDIR" \
        -t "$THREADS" \
        -a "$ASSEMBLY" \
        --metabat2 \
        --maxbin2 \
        --concoct \
        "$R1" \
        "$R2"

    echo "MetaWRAP binning finished for $i"

    # Cleanup decompressed FASTQ files
    rm -f "$R1" "$R2"

done

# Remove temporary working directory if empty
rmdir "$WORKDIR" 2>/dev/null || true

echo "All done."



# 旧版本的metawrap运行策略
# metawrap进行Binning，metabat2_bins/maxbin2_bins/concoct_bins，没办法这里只能用fastq,而不是fastq.gz
metawrap binning -o /home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB6070_ZellerG_2014/${i} \
  -t 24 -a /home/u2015038/CGJ_CohortAnalysis/megahit/PRJEB6070_ZellerG_2014/${i}/ZellerG2014_${i}.contigs.fa \
  --metabat2 --maxbin2 --concoct \
  /home/u2015038/CGJ_CohortAnalysis/PRJEB6070_ZellerG_2014/${i}/${i}_1.fastq /home/u2015038/CGJ_CohortAnalysis/PRJEB6070_ZellerG_2014/${i}/${i}_2.fastq
# 不需要你多此一举的到处挪来挪去的文件
# DAS_Tool整合bin结果，用于DAS_Tool的输入文件
# 到这一步不需要改Bins的名字或者Bins里面的Contigs名字，直接用metawrap输出的文件夹就行
# 等DAS_Tool整合bin结果再统一按照项目名字改名

# 在Conda DAS_tool evn 下运行Fastatobins.sh, bash Fastatobins.sh
"""),
    # MAGs步骤-2025.sh (line 801)
    "refinement": ("DAS Tool inputs and bin refinement", r"""#!/bin/bash

set -uo pipefail
shopt -s nullglob
# 这个脚本用于将metawrap输出的bin文件夹中的.fa文件转换成DAS_Tool需要的tsv格式，输出到指定目录
INBASE="/home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/LDBinning"
OUTDIR="/home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/LDBinning/tsv"

mkdir -p "$OUTDIR"

for sample_dir in "$INBASE"/{CG,EG,HG}*; do
    [ -d "$sample_dir" ] || continue

    sample=$(basename "$sample_dir")

    echo "===== Processing sample: $sample ====="

    for bin_dir in "$sample_dir"/*_bins; do
        [ -d "$bin_dir" ] || continue

        bin_name=$(basename "$bin_dir")
        method=${bin_name%_bins}

        # Skip work_files if it somehow matches
        [[ "$bin_name" == *work_files* ]] && continue

        fa_files=( "$bin_dir"/*.fa )

        if [ ${#fa_files[@]} -eq 0 ]; then
            echo "[SKIP] No .fa files found in: $bin_dir"
            continue
        fi

        out_tsv="${OUTDIR}/PRISM_${sample}_${method}.tsv"

        echo "[RUN] $sample | $method"
        echo "      Input : $bin_dir"
        echo "      Output: $out_tsv"

        Fasta_to_Contig2Bin.sh -e fa -i "$bin_dir" > "$out_tsv"

    done
done


# 正式进行DAS_Tool整合+refine+rename,bin
# 保证万一，所有Bins在renames前的结果，也就是DAS_Tool输出的结果禁止删除
DAS_Tool -i /home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB6070_ZellerG_2014DAS_Tools/tsv/PRJEB6070_ERR478958_concoct.tsv,/home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB6070_ZellerG_2014DAS_Tools/tsv/PRJEB6070_ERR478958_maxbin2.tsv,/home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB6070_ZellerG_2014DAS_Tools/tsv/PRJEB6070_ERR478958_metabat2.tsv \
  -l concoct,maxbin2,metabat2 \
  -c /home/u2015038/CGJ_CohortAnalysis/megahit/PRJEB6070_ZellerG_2014/ERR478958/ZellerG2014_ERR478958.contigs.fa \
  -o /home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB6070_ZellerG_2014DAS_Tools/${i}/${i} --write_bins -t 24 # 需要两个/${i}/${i}，否则乱七八糟
"""),
    # MAGs步骤-2025.sh (line 854)
    "bin-management": ("Project naming and file organization", r'''# python Renamefileandaddfilenames_ForDAStoolOut-20251122.py ERR478958_DASTool_bins ERR478958_DASTool_binsRename
### Python script to rename files in DASTool output directories by adding a prefix based on the directory name
## Renamefileandaddfilenames_ForDAStoolOut-20251122.py
## Pythons cript to rename files in DASTool output directories by adding a prefix based on the directory name and modifying the contents of the files
## 这里的Renamefileandaddfilenames_ForDAStoolOut-20251122.py脚本仅仅用于防止cat fna/faa的时候出现重名罢了，之前megahit出现过，SPADES是否出现未知，以防万一。
for i in `ls /home/u2015038/FSZ/Data/Binning | grep -E '^(CG|EG|HG)'`; do
    folder_name=$(basename "$i")
    python ZSF_DasTool_Rename.py \
        "/home/u2015038/FSZ/Data/Binning/DasTool/${folder_name}/${folder_name}_DASTool_bins" \
        "/home/u2015038/FSZ/Data/Binning/DasTool_Rename/"
done
######### bash codes
#!/bin/bash

BASE_DIR="/home/u2015038/FSZ/Data/Binning"
DASTOOL_DIR="${BASE_DIR}/DasTool"
OUTPUT_DIR="${BASE_DIR}/DasTool_Rename"
SCRIPT="ZSF_DasTool_Rename.py"

mkdir -p "${OUTPUT_DIR}"

for sample_dir in "${BASE_DIR}"/CG* \
                  "${BASE_DIR}"/EG* \
                  "${BASE_DIR}"/HG*; do

    # Skip unmatched patterns / non-directories
    [[ -d "${sample_dir}" ]] || continue

    folder_name=$(basename "${sample_dir}")

    input_dir="${DASTOOL_DIR}/${folder_name}/${folder_name}_DASTool_bins"

    # Check whether DASTool bins exist
    if [[ ! -d "${input_dir}" ]]; then
        echo "Warning: directory not found, skipping:"
        echo "  ${input_dir}"
        continue
    fi

    echo "Processing ${folder_name} ..."

    python3 "${SCRIPT}" \
        "${input_dir}" \
        "${OUTPUT_DIR}"

done

echo "Done."


################################## 特别注意这里针对的>k数字_开头的contig names进行修改 ##################################
import os
import shutil
import argparse
import re


def get_sample_prefix(input_dir):
    """
    Examples:

    input directory basename:
        L1MKK1701136-H3_DASTool_bins
    -> H3

        L1mixJK281-H1MIX_DASTool_bins
    -> H1MIX

        L1MKK1701146-TH1_DASTool_bins
    -> TH1

    Also supports:
        H3_DASTool_bins
    -> H3
    """

    dirname = os.path.basename(os.path.normpath(input_dir))

    # Remove the unwanted suffix
    dirname = re.sub(r"_DASTool_bins$", "", dirname)

    # If directory contains "-", take only the part after the last "-"
    if "-" in dirname:
        prefix = dirname.rsplit("-", 1)[1]
    else:
        prefix = dirname

    return prefix


def rename_files(input_dir, output_dir):

    prefix = get_sample_prefix(input_dir)

    print(f"Input directory : {input_dir}")
    print(f"Sample prefix   : {prefix}")

    for file_name in os.listdir(input_dir):

        file_path = os.path.join(input_dir, file_name)

        # Skip subdirectories
        if os.path.isdir(file_path):
            continue

        # ------------------------------------------------------
        # Rename output file
        #
        # concoct_bin.81.fa
        # ->
        # H3_concoct_bin.81.fa
        # ------------------------------------------------------
        new_name = f"{prefix}_{file_name}"
        new_path = os.path.join(output_dir, new_name)

        # Avoid accidental overwriting
        if os.path.exists(new_path):
            raise FileExistsError(
                f"Output file already exists: {new_path}"
            )

        shutil.copy(file_path, new_path)

        print(f"Copied: {file_name} -> {new_name}")

        # ------------------------------------------------------
        # Modify FASTA headers
        #
        # >NODE_4114_length_7405_cov_5.640693
        # ->
        # >H3_NODE_4114_length_7405_cov_5.640693
        # ------------------------------------------------------
        with open(new_path, "r") as f:
            lines = f.readlines()

        modified_lines = []

        for line in lines:

            line = line.rstrip("\n")

            if line.startswith(">NODE_"):
                line = f">{prefix}_{line[1:]}"

            modified_lines.append(line)

        with open(new_path, "w") as f:
            f.write("\n".join(modified_lines) + "\n")


def main():

    parser = argparse.ArgumentParser(
        description="Rename DAS Tool bins and add sample prefix to SPAdes NODE headers."
    )

    parser.add_argument(
        "input",
        help="Input *_DASTool_bins directory"
    )

    parser.add_argument(
        "output",
        help="Output directory"
    )

    args = parser.parse_args()

    if not os.path.isdir(args.input):
        print(f"Error: input directory does not exist: {args.input}")
        return

    os.makedirs(args.output, exist_ok=True)

    rename_files(args.input, args.output)


if __name__ == "__main__":
    main()
'''),
    # MAGs步骤-2025.sh (line 1033)
    "quality": ("Quality assessment and dereplication", r"""# 每个项目dRep一次，没三个dRep项目再dRep一次
# dRep前先用checkm做quality质量文件，不要用dRep自带的checkm
# 鉴于checkm太太太慢了，用checkm2做quailty，已经安装好了，激活比较麻烦
source ~/.bashrc
source /home/u2015038/source
conda activate checkm2
checkm2 predict --threads 30 --input /home/u2015038/CGJ_CohortAnalysis/Binning/PRJEB7774_FengQ_2015DAS_ToolsRename \
    --output-directory /home/u2015038/CGJ_CohortAnalysis/checkM2/PRJEB7774_FengQ_2015DAS_ToolsRenameCheckM2 --threads 30 -x fa --force
# 得到的quality_report.tsv需要修改下，直接用excel修改就好，增加genome列（bin名字+'.fa'）, completeness, contamination改成小写
# genome
# ERR478958_concoct_bin.33.fa
# ERR478958_concoct_bin.49.fa
好了，到这里MAGs的质量评估就完成了，接下来就是dRep了，dRep的输入文件是checkm2的quality_report.tsv，输出文件是dRep的结果文件夹，里面有一个summary表格，里面有每个bin的质量信息和代表bin的信息，还有一个代表bin的fasta文件夹，里面有每个bin的fasta文件，按照这个fasta文件进行后续分析就好了。
剩下的怎么找到序列和计算TPM的步骤看CGJCohortAnalysisSrtips.tex里面的说明，主要是用python脚本提取序列，然后用R脚本计算TPM，最后进行统计分析和可视化。
dRep dereplicate /home/u2015038/CGJ_CohortAnalysis/dRep/T920260216CheckM2dRep -g /home/u2015038/CGJ_CohortAnalysis/dRep/T920260216/*.fa -pa 0.9 -sa 0.95 -cm larger -con 10 -p 32 --genomeInfo /home/u2015038/CGJ_CohortAnalysis/checkM2/T920260216_CheckMResult/quality_report.tsv
"""),
    # MAGs步骤-2025.sh (line 1049)
    "annotation": ("Functional annotation", r"""# Eggnog注释，输入文件是dRep输出的代表bin的fasta文件，输出文件是eggnog的注释结果文件夹，里面有每个bin的注释结果文件，按照这个注释结果文件进行后续分析就好了。
source ~/.bashrc
conda activate eggnog

for f in /home/u2015038/CGJ_CohortAnalysis/IBD_Binning/IBD_CohortAnalysisMAGs/Prodigal/faa/*.faa; do
    [ -e "$f" ] || { echo "No .faa files found"; exit 1; }

    i=$(basename "$f" .faa)

    emapper.py \
        -i "$f" \
        --output "$i" \
        --output_dir "/home/u2015038/CGJ_CohortAnalysis/IBD_Binning/IBD_CohortAnalysisMAGs/Eggnog" \
        -m diamond \
        -d bact \
        --cpu 24 \
        --data_dir "/home/u2015038/Data_base/eggnog_db"
done
ok,我们继续更新，这把更新怎么用BAW-MEM的TMP的KEGG数据去。20260709
以上空白内容缺失就是ILALAA和EGGNOG里面注释数据提从结果里面提取，然后抽取Sequences-ID,然后开脚本抽this_script_is_use_for_extract_seq_want-20250703Version3.1.2Singlefile.py提取到prodigal注释后的fna（合并，注意啊后面接的是BWA-MEM这里需要用fna，也不需要CD-HIT）
用R把数据处理成TPM，然后处理，这里有点麻烦的是怎么用这个TPM数据合并成Pathway的丰度
20260922强调，TPM之后只允许用Bowtie2计算，而且要先用prokka翻译之后的fna文件去做index，之后用Bowtie2比对，然后`samtools sort -o bam`，之后用`samtools idxstats`计算丰度，最后用R计算TPM.就是老规矩，只不过把BWA-MEM换成了Bowtie2，其他的都一样。



## Bowtie2 build index
bowtie2-build /home/u2015038/FSZ/Data/FunctionMAGs384_FSZ/TPM/FSZProdigal.fna /home/u2015038/FSZ/Data/FunctionMAGs384_FSZ/TPM/Bowite2_index/FSZMAGs364
"""),
    # MAGs步骤-2025.sh (line 1077)
    "abundance": ("Read mapping and abundance notes", r"""## Bowtie2比对计算TPM
# 直接输出为sored.bam文件，之后用samtools idxstats计算丰度，最后用R计算TPM
# 上面的Renamefileandaddfilenames_ForDAStoolOut-20251122.py脚本已经把每个bin的fna文件的contig名字改成了样品编号_开头的名字，不是MAGs。
## 另外需要注意的是，在用MAGs的fna文件求解蛋白丰度的时候，这里rename针对修改的是组装用的Rawdata的样品编号，不用MAGs的完整名字是防止“>”的名字太长报错，
## 而MAGs的名字可以在用R处理的时候加上，逻辑为读取的当前MAGs丰度的时候用当前读取的文件名新建一列作为MAGs的编号，如下：
# sample_ids <- gsub(
#   "(_BASeq.tsv)$",
#   "",
#   basename(tsv_files)
# )
source ~/.bashrc
conda activate biobakery4

for R1 in /home/u2015038/FSZ/Data/CleanData/*_1.fastq.gz; do

    i=$(basename "$R1" _1.fastq.gz)

    R2=/home/u2015038/FSZ/Data/CleanData/${i}_2.fastq.gz

    echo "Processing ${i} ..."

    bowtie2 \
        -p 16 \
        -x /home/u2015038/FSZ/Data/FunctionMAGs384_FSZ/TPM/Bowite2_index/FSZMAGs364 \
        -1 "$R1" \
        -2 "$R2" \
    | samtools sort \
        -@ 16 \
        -o /home/u2015038/FSZ/Data/FunctionMAGs384_FSZ/TPM/Bam/${i}.sorted.bam

    samtools index \
        /home/u2015038/FSZ/Data/FunctionMAGs384_FSZ/TPM/Bam/${i}.sorted.bam

done

用Humann3做就好了，管他的，只要是pathway
humann -i /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs_pathway/humann_MAGs_reads_keggpathway_CGJ_MAGs_D2_concoct_bins.15_sub.tsv -o /home/u2015038/TMP/humann_MAGs_reads_keggpathway_CGJ_MAGs_D2_concoct_bins.15_sublegacy --threads 6 --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc --input-format genetable
其中humann_MAGs_reads_keggpathway_CGJ_MAGs_D2_concoct_bins.15_sub.tsv长这样,20261026更新，全部切换成TPM数据后再用humann3做pathway分析，humann3的输入文件是TPM数据，格式如下:
for i in `ls /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway |  awk -F '\\.' '{print $1}'`; do `humann -i /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/${i}.sorted_TMP_TPMhumann3pathway.tsv -o /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/PathOUT/${i}_Hum3pathway --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc  --input-format genetable --threads 6`; done

```
KEGG_ko	CGJ_MAGs_D5-1_concoct_bins.65
K00001	0
K00001,K00344	0
K00001,K04072	0
K00001,K13953	0
K00001,K18369	0
K00002	0
K00002,K06221	0
K00003	0
K00003,K07166	0
K00004	0
K00004,K00008,K05351	0
```
那么是不是把我TPM数据处理成这个格式就可以了，后续的分析就可以用humann3的结果进行分析了？
测试结果可行，需要注意R要用write.table函数输出的时候，sep="\t"，row.names=FALSE，col.names=TRUE，quote=FALSE，这样输出的文件才是humann3可以识别的格式。
humann -i SRR5935740_ILAIAA_TPMhumann3pathway.tsv -o SRR5935740_ILAIAA_TPMhumann3pathwaysublegacy --thread 8 --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc --input-format genetable



# Phylophlan
source ~/.bashrc
mamba activate phylophlan
THREADS=${SLURM_CPUS_PER_TASK:-16}
phylophlan \
    -i /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/LD_RenameMAGsdRep/dereplicated_genomes \
    -d /home/u2015038/Data_base/phylophlan/phylophlan/ \
    --diversity low \
    -f /home/u2015038/supermatrix_aa.cfg \
    --nproc "${THREADS}" \
    --genome_extension fa \
    --force_nucleotides \
    -o /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/phylophlan_LD
"""),
    # MAGs步骤-2025.sh (line 1151)
    "protein-notes": ("Reference and annotation notes", r"""# 20260709更新，标准protein sequence在Uniport的获取方法
1. Go to UniProt → UniProtKB and search each enzyme separately
2. taxonomy_id:2， to restrict results to Bacteria, and initially: reviewed:true，to retain manually curated Swiss-Prot entries.
3. Summary:
(protein_name:"bile salt hydrolase" OR
 protein_name:"choloylglycine hydrolase")
 AND taxonomy_id:2
 AND reviewed:true
4. can also search the EC number:
ec:3.5.1.24 AND taxonomy_id:2 AND reviewed:true
5. 所以我建议：使用 protein_name OR EC number 进行搜索，taxonomy_id:2 AND reviewed:true 进行限制，最后下载FASTA格式的序列文件，同时下载默认选项卡打包的tsv文件即可。
6. 但是这个蛋白名字太长了，缩短点好了，脚本如下：
`sed '/^>/ s/ .*$//' BA_reference.fasta > BA_reference_short_header.fasta`
7. 之后就用Blastp做比对，先把BA_reference_short_header.fasta做成blastdb数据库，然后用blastp比对每个样本的prodigal翻译后的faa文件，找到目标序列的相似性。后面接入fna的TMP去标定/标记就好了,没有标记中的就填上Eggnog的注释结果。再标记不上就不管了`NA`.
`makeblastdb -dbtype prot -in Clostridium_sporogenes_strain_NCIMB_10696_CP009225.1_3444.fasta -input_type fasta -out /home/u2015038/CGJ_analysis/ILA_IA_TEST/BlastP/Clostridium_sporogenes_strain_NCIMB`
for i in `ls /home/u2015038/CGJ_CohortAnalysis/IBD/IBD_MAGs876 | awk -F '\\.fa' '{print $1}'`; do `blastp -query /home/u2015038/CGJ_CohortAnalysis/IBD_Binning/IBD_CohortAnalysisMAGs/Prodigal2/faa/${i}.faa -out /home/u2015038/CGJ_CohortAnalysis/IBD_Binning/IBD_CohortAnalysisMAGs/ILAIAA_TPM/ILA_IA_combind_CLOSPO_Cohort2/${i}_ILA_LA_prot_CohortIBD2.tsv -db /home/u2015038/CGJ_analysis/ILA_IA_combind/ILA_IA_combind_CLOSPO_seq_index/ILA_IA_combind_CLOSPO -num_threads 16 -evalue 1e-10 -max_target_seqs 5 -outfmt 6`;done
8. 把TPM数据计算出来，下机的数据没有转化成最终可用的TMP，需要先添加title
DIR=/home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/Result_TPM

for i in "$DIR"/*.sorted_TPM.tsv; do
    echo "Processing: $(basename "$i")"
    sed -i '1i GeneID\tlength\tmapped_read\tunmapped_read' "$i"
done
完毕后本地处理，需要脚本Samtools_caculation_of_TPM.py
python Samtools_caculation_of_TPM.py /desktop/Desktop/CGJ_Analysis/LiuDan/Data/Result_TPM
9. 使用脚本处理，目的（1）合并各个单独的TPM文件，生成一个总的TPM矩阵文件；（2）与Eggnog注释结果进行整合，生成一个包含TPM和KO_number的表，用于Humann3的输入,计算Pathway的丰度。
"""),
    # MAGs步骤-2025.sh (line 1177)
    "pathways": ("Pathway and correlation analysis notes", r"""humnan3 pathway计算sbatch
#!/bin/bash
#SBATCH --job-name=LDPathway
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=6
#SBATCH --error=/home/u2015038/TMP/Humann3LDPathway_%J.err.log
#SBATCH --output=/home/u2015038/TMP/Humann3LDPathway_%J.out.log

source ~/.bashrc
conda activate biobakery4

for i in `ls /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway |  awk -F '\\.' '{print $1}'`; do `humann -i /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/${i}.sorted_TMP_TPMhumann3pathway.tsv -o /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/PathOUT/${i}_Hum3pathway --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc  --input-format genetable --threads 6`; done

humann_join_tables --input /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/PathOUT/LD_Summary/ --output /home/u2015038/CGJ_CohortAnalysis/LiuDan_BA/FunctionMAGs99_LD/LiuDa_TPMhumann3pathway/PathOUT/LD_PathWayCombind.tsv
这些步骤就是PATHWAY的丰度计算，用TPM数据借助Humann3进行Pathway计算。
这里有个细节，就是你把KO_number编号为空的带入到humann3计算Pathway的时候，Humann3不会改变ko的值，也就是pathway的结果。换句话说，KO_number为空的不会影响Humann3计算Pathway的结果而且把KO_number为空的序列加入到最终结果中重新计算，最后结果加和后也不均一。所以，空值的KO_number序列不参与Humann3计算Pathway的结果。

10.不要想着用某个通路BlasP的结果去更新Eggnog的结果，这会导致Eggnog整体分析变样，直接只提取某个你感兴趣的通路KO_number的BlasP的结果抽取为TPM的值。



## How to SparCC，SparCC只能用于OTU table, 你企图用relativa abundance table去做SparCC是错误的，结果太小了
## SparCC的原理就是基于OTU table的稀疏性和相关性去计算相关性矩阵，relativa abundance table已经经过归一化处理，
##  稀疏性和相关性都被破坏了，所以不能用relativa abundance table去做SparCC。
使用SparCC-master即可，https://github.com/dlegor/SparCC/blob/master/README.md
1
python Compute_SparCC.py -n FSZ_SparCC -di FSZ_Menterotype_agg_Genus.csv -ni 100 -xi 50 -th 0.1 --save_cor FSZ_SparCC/cor_sparcc.csv
2
python MakeBootstraps.py FSZ_Menterotype_agg_Genus.csv -n 100 -t permutation_#.txt -p FSZ_SparCC/
3
for i in `seq 0 99`;
do
  python Compute_SparCC.py -di FSZ_SparCC/permutation_$i.txt -ni 100 -xi 50 -th 0.1 --save_cor FSZ_SparCC/perm_cor_$i.csv
done
4
python PseudoPvals.py FSZ_SparCC/cor_sparcc.csv FSZ_SparCC/perm_cor_#.csv 100  -o FSZ_SparCC/pvals_two_sided.csv -t two_sided

## 既然如此，我们来玩Entertype
"""),
    # run_esearch_all-20260509.sh (line 1)
    "sra": ("Run metadata lookup with Entrez Direct", r"""#!/bin/bash
# 这个是linux脚本，用来SRR编号查NCBI上全部结果

INPUT="NoCDOther_ENASelectNoGenderesearch.txt"
OUTPUT="NoCDOther_ENASelectNoGender_runinfo.csv"
LOG="NoCDOther_ENASelectNoGender_esearch.log"

> "$OUTPUT"
> "$LOG"

first=1

while IFS= read -r srr <&3 || [ -n "$srr" ]; do

    # clean Windows CR and spaces
    srr=$(echo "$srr" | tr -d '\r' | xargs)

    # skip empty line
    [ -z "$srr" ] && continue

    echo "Searching $srr ..." | tee -a "$LOG"

    tmp="${srr}.runinfo.tmp"

    esearch -db sra -query "$srr" | efetch -format runinfo > "$tmp"

    if [ ! -s "$tmp" ]; then
        echo "FAILED or EMPTY: $srr" | tee -a "$LOG"
        rm -f "$tmp"
        continue
    fi

    if [ "$first" -eq 1 ]; then
        cat "$tmp" >> "$OUTPUT"
        first=0
    else
        tail -n +2 "$tmp" >> "$OUTPUT"
    fi

    rm -f "$tmp"

    sleep 0.3

done 3< "$INPUT"

echo "Done. Results written to: $OUTPUT"
echo "Log written to: $LOG"
"""),
    # CGJ_DAStools.job (line 1)
    "das-job": ("SLURM bin refinement job", r"""#!/bin/bash
#SBATCH --job-name=DAS_tools2
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --error=/home/u2015038/TMP/DAS_tools2_%J.err.log
#SBATCH --output=/home/u2015038/TMP/DAS_tools2_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --prune_level 2 --merge-level 20,0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --careful_bubble


#conda activate DAS_tool
#cd /home/u2015038/ENTER/envs/DAS_tool/bin
#for dir in `ls /home/u2015038/metagenome/Contigs`; do     for i in `ls /home/u2015038/metagenome/Binning1/${dir} | awk -F '_' '{print $1}'`; do         Fasta_to_Contig2Bin.sh -e fa -i /home/u2015038/metagenome/Binning1/${dir}/${i}_bins/ > /home/u2015038/metagenome/DAS_tools1/PRJEB47061Summary/${dir}_${i}.tsv;     done; done
source ~/.bashrc

conda activate DAS_tool

for i in `ls /home/u2015038/metagenome/Binning2`; do `DAS_Tool -i /home/u2015038/metagenome/DAS_tools2/PRJNA429990Summary/${i}_concoct.tsv,/home/u2015038/metagenome/DAS_tools2/PRJNA429990Summary/${i}_maxbin2.tsv,/home/u2015038/metagenome/DAS_tools2/PRJNA429990Summary/${i}_metabat2.tsv -l concoct,maxbin2,metabat2 -c /home/u2015038/metagenome/Contigs2/${i}/MAGs_${i}.contigs.fa -o /home/u2015038/metagenome/DAS_tools2/${i} --write_bins`;done
"""),
    # DAS_Tool脚本.txt (line 1)
    "das-shell": ("Alternative DAS Tool command", r"""for i in `ls Metawrap_binning | grep 'CGJ' | awk -F "_" '{print $3}'`;do `DAS_Tool -i /TMP/CGJ_analysis/Metawrap_binning/CGJ_MAGs_${i}/concoct_bins/CGJ_MAGs_${i}_concoct.tsv,/TMP/CGJ_analysis/Metawrap_binning/CGJ_MAGs_${i}/maxbin2_bins/CGJ_MAGs_${i}_maxbin2.tsv,/TMP/CGJ_analysis/Metawrap_binning/CGJ_MAGs_${i}/metabat2_bins/CGJ_MAGs_${i}_metabat2.tsv -l concoct,maxbin2,metabat2 -c /TMP/CGJ_analysis/MAGs/CGJ_MAGs_${i}.contigs.fa -o /TMP/CGJ_analysis/Das_tool/${i}/${i}_DAS_Tool_refinement --write_bins -t 12`;done
"""),
    # MAGs_prodigal.sh (line 1)
    "prodigal": ("Batch protein prediction", r"""for i in `ls MAGs_refine/ | awk -F '.fa' '{print $1}'`;do
    prodigal -a /TMP/CGJ_analysis/MAGs_Protein/MAGs_faa/${i}.faa -d /TMP/CGJ_analysis/MAGs_Protein/MAGs_fna/${i}.fna -f gff -g 11 -o /TMP/CGJ_analysis/MAGs_Protein/MAGs_prodigal_gff_stats/${i}.gff -p single -s /TMP/CGJ_analysis/MAGs_Protein/MAGs_prodigal_gff_stats/${i}.stat -i /TMP/CGJ_analysis/MAGs_Protein/MAGs_refine/${i}.fa -c
    done
"""),
    # ProjectZLP_MAGs_Single_prodigal.job (line 1)
    "prodigal-job": ("SLURM protein prediction job", r"""#BSUB -q NJAU
#BSUB -e /gss1/home/zxx01/ProjectZLP_Binning/20230217_Prodigal_%J.err
#BSUB -o /gss1/home/zxx01/ProjectZLP_Binning/20230217_Prodigal_%J.out
#BSUB -n 4      #这边是核心数量可以改
#BSUB -R "span[ptile=4]"   #这边是核心数量保持一致,如果跨节点并行删除这行

source /gss1/env/prokka_v1.13.4.env


for i in `ls /gss1/home/zxx01/ProjectZLP_Binning/ProjectZLP_MAGs_DAD_Tool_checkM_Result_dRep_0215/dereplicated_genomes/ | awk -F '\.' -v OFS="\." '{print $1,$2}'`;do `prodigal -a /gss1/home/zxx01/ProjectZLP_Binning/ProZLP_single_Prodigal/Protein/${i}.faa -d /gss1/home/zxx01/ProjectZLP_Binning/ProZLP_single_Prodigal/Nucleotied/${i}.fna -f gff -g 11 -o /gss1/home/zxx01/ProjectZLP_Binning/ProZLP_single_Prodigal/${i}.gff -p single -s /gss1/home/zxx01/ProjectZLP_Binning/ProZLP_single_Prodigal/${i}.stat -i /gss1/home/zxx01/ProjectZLP_Binning/ProjectZLP_MAGs_DAD_Tool_checkM_Result_dRep_0215/dereplicated_genomes/${i}.fa -c`;done
"""),
    # Blastern运行代码.txt (line 1)
    "blast": ("Nucleotide search notes", r"""#建库代码
makeblastdb -in Faecalibaculum_16s_From_NCBI.fasta -dbtype nucl -parse_seqids -out /gss1/home/zxx01/Genus_Faecalibaculum_ncbi_dataset/Faecalibaculum_16s_From_NCBI/Faecalibaculum_db/Faecalibaculum_16s_MAGs_Total.fasta_blastn_index
#
blastn -query g__Faecalibaculum_OTU_F-2.fasta -db /gss1/home/zxx01/Genus_Faecalibaculum_ncbi_dataset/Faecalibaculum_16s_From_NCBI/Faecalibaculum_db/Faecalibaculum_16s_MAGs_Total.fasta_blastn_index -evalue 1e-6 -outfmt 6 -num_threads 6 -out out_file
"""),
    # GeneMiningProcessMAGs.py (line 1)
    "gene-notes": ("Mixed shell and R analysis notebook", r"""# 用于挖掘目标序列和我自己组装MAGs的方法和步骤
# 1. 查文献找到已经被证明的具有目的基因的序列
# 1.1 用上述序列blastp对比MAGs中的序列
# 1.2 把MAGs的fna序列提取出来建库index，然后用samtools计算fastq.gz中的TPM
# 2. 如果上面1.1中结果不好，就扩大搜索范围uniport50/90/100库下载明确标记的序列
# 2.1 重复1.1过程，类似/home/u2015038/CGJ_analysis/ILA_IA_combind/CGJ_MAGsCombindUnmapped_dRep_BlastP.job
# 2.2 重复1.2过程，用提出出来的fna序列提取出来建库index，然后用samtools计算fastq.gz中的TPM

# 这两部证据在/home/u2015038/CGJ_analysis/CGJ_MAGs_CombindUnmappedReads_ILAIAA_TPM/ILALAA_filtered_sequences.fna和/home/u2015038/CGJ_analysis/ILA_IA_combind/CGJ_MAGsCombindUnmapped_dRep_BlastP.job中
# 以贵哥Tryptophanase基因为例,文章查出来的序列文件为C_sporogenes_15579_CLOSPO_00306_316.fasta，后面发现结果不行，直接跳到2开始
# 2.1中下载的序列文件最终合并为ILA_IA_combind_CLOSPO_ProTseq.fasta
# 使用blastp对ILA_IA_combind_CLOSPO_ProTseq.fasta建立index，然后用AllBins609蛋白全部序列进行比对，脚本为AllBinsdRep_BlastP.job
for i in `ls /home/u2015038/metagenome/ProdigalAllbins609/faa | awk -F '\\.faa' '{print $1}'`;
do `blastp -query /home/u2015038/metagenome/ProdigalAllbins609/faa/${i}.faa \
    -out /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_combind/${i}_ILA_LA_prot_result.tsv \
        -db /home/u2015038/CGJ_analysis/ILA_IA_combind/ILA_IA_combind_CLOSPO_seq_index/ILA_IA_combind_CLOSPO \
            -num_threads 16 -evalue 1e-10 -max_target_seqs 5 -outfmt 6`;done
# 2.1 使用R脚本处理处理上述结果，AllBins_ILA_LAA_result.R
# 其中有bug懒得解决了，后面注意点就是了
# （1）acdA_headNames.tsv；FldB_FldC_headNames.tsv；fldB_headNames.tsv；fldC_headNames.tsv；fldH_headNames.tsv；fldI_headNames.tsv优先放文件夹，C_sporogenes_15579_CLOSPO_00306_316_headNames.tsv最后文件夹里面
# （2）输出结果太多了，发现有跨Bins的Seq_ID出现，懒得搞了直接删除夸Bins的Seq_ID就行了，但是建议还是按照这个R脚本最后方法检查下
# AllBins_ILA_LAA_result.R
# AllBins_ILA_LAA_result.R
# AllBins_ILA_LAA_result.R
library(tidyverse)
setwd("C:/Users/Rainjie/Desktop/Temp_files/AllBins/AllBinsdRep_ILA_IA_combind")
tsv_files <- list.files(pattern = "\\.tsv$", full.names = TRUE)
col_names <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
               "qstart", "qend", "sstart", "send", "evalue", "bitscore")

# Combine all .tsv files as list of data.frames
combined_df <- lapply(tsv_files, function(file) {
  read.table(file, header = FALSE, sep = "\t", col.names = col_names, stringsAsFactors = FALSE)
})

# Name each list element using sample ID
sample_ids <- gsub("(_ILA_LA_prot_result.tsv)$", "", basename(tsv_files))
names(combined_df) <- sample_ids

# Prefix each qseqid with its corresponding sample ID
combined_df <- Map(function(df, id) {
  df$qseqid <- paste(id, df$qseqid, sep = "_")
  return(df)
}, combined_df, names(combined_df))

# Merge into one data.frame
final_df <- dplyr::bind_rows(combined_df)
# EDU39251.1 == Permease
# EDU39252.1 == fldL
# EDU39253.1 == fldA
# EDU39254.1 == fldI
# EDU39255.1 == fldB
# EDU39256.1 == fldC
# EDU39257.1 == acdA
# EDU39258.1 == etfB
# EDU39259.1 == etfA
# EDU39260.1 == `315`
# EDU39261.1 == fldH
final_df$Tryptophan_metabolism <- coalesce(
  recode(final_df$sseqid,
         "EDU39251.1" = "Permease",
         "EDU39252.1" = "fldL",
         "EDU39253.1" = "fldA",
         "EDU39254.1" = "fldI",
         "EDU39255.1" = "fldB",
         "EDU39256.1" = "fldC",
         "EDU39257.1" = "acdA",
         "EDU39258.1" = "etfB",
         "EDU39259.1" = "etfA",
         "EDU39260.1" = "315",
         "EDU39261.1" = "fldH"),
  final_df$sseqid  # fallback if not matched
)
# write.csv(final_df, "CGJ_MAGsCombindUnmapped_CLOSPO_FldB_FldC_BlastCombind_result.csv",row.names = F)

####
####
####
####
####
# prefix <- sub("_(k141_.*)", "", final_df$qseqid)
# suffix <- sub(".*_(k141_.*)", "\\1", final_df$qseqid)
# df1 <- final_df %>%
#   separate(qseqid, into = c("ID", "Seq_ID"), sep = "_(?=k141)", remove = FALSE) %>%
#   separate(sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|", fill = "left", remove = FALSE)
final_df -> df
df_filled <- df %>%
  separate(
    sseqid,
    into = c("sseqid_1", "sseqid_2", "sseqid_3"),
    sep = "\\|",
    fill = "left"
  ) %>%
  rowwise() %>%
  mutate(
    # Find the last non-NA value in the row (from right to left)
    fill_val = coalesce(sseqid_3, sseqid_2, sseqid_1),

    sseqid_1 = if_else(is.na(sseqid_1), fill_val, sseqid_1),
    sseqid_2 = if_else(is.na(sseqid_2), fill_val, sseqid_2),
    sseqid_3 = if_else(is.na(sseqid_3), fill_val, sseqid_3)
  ) %>%
  select(-fill_val) %>%
  ungroup()
df_filled <- df_filled %>% separate(qseqid, into = c("ID", "Seq_ID"), sep = "_(?=k141)", remove = FALSE)
####
# acdA_headNames <- read.csv('acdA_headNames.tsv',sep = "\t", col.names = c('sseqid'))
# acdA_headNames <- separate(acdA_headNames, sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|") %>%
#   select(-sseqid_1)
# tsv_files2 <- list.files(pattern = "acdA_headNames.tsv$", full.names = TRUE)
# head_ids <- gsub("(_headNames.tsv)$", "", basename(tsv_files2))
# acdA_headNames$headNames <- head_ids
####
setwd("C:/Users/Rainjie/Desktop/Temp_files/AllBins/Prot_Headnames")
tsv_files2 <- list.files(pattern = "\\.tsv$", full.names = TRUE)
combined_df2 <- lapply(tsv_files2, function(file) {
  read.table(file, header = FALSE, sep = "\t", stringsAsFactors = FALSE, col.names = c('sseqid'))
})
head_ids <- gsub("(_headNames.tsv)$", "", basename(tsv_files2))
names(combined_df2) <- head_ids
###
combined_df2 <- Map(function(df, id) {
  df$headNames <- id   # <- use the specific `id`, not the whole vector
  df
}, combined_df2, head_ids)
final_df2 <- dplyr::bind_rows(combined_df2)
final_df2 -> final_df3
final_df3 <- separate(final_df2, sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|") %>%
  select(-sseqid_1)
CLOSPO_00306_316 <- read.csv('C_sporogenes_15579_CLOSPO_00306_316_headNames.tsv',header = FALSE, sep = "\t", stringsAsFactors = FALSE, col.names = c('sseqid'))
CLOSPO_00306_316_separate <- CLOSPO_00306_316 %>%
  mutate(
    accession = sub(" .*", "", sseqid),
    description = sub("^[^ ]+ ", "", sseqid)
  )
CLOSPO_00306_316_separate$accession <- gsub(">", "", CLOSPO_00306_316_separate$accession)
CLOSPO_00306_316_separate$CLOSPO_Tryptophan_metabolism <- coalesce(
  recode(CLOSPO_00306_316_separate$accession,
         "EDU39251.1" = "Permease",
         "EDU39252.1" = "fldL",
         "EDU39253.1" = "fldA",
         "EDU39254.1" = "fldI",
         "EDU39255.1" = "fldB",
         "EDU39256.1" = "fldC",
         "EDU39257.1" = "acdA",
         "EDU39258.1" = "etfB",
         "EDU39259.1" = "etfA",
         "EDU39260.1" = "315",
         "EDU39261.1" = "fldH"),
  CLOSPO_00306_316_separate$accession  # fallback if not matched
)
CLOSPO_00306_316_separate$sseqid <- NULL
colnames(CLOSPO_00306_316_separate) <- colnames(final_df3)
final_df4 <- rbind(CLOSPO_00306_316_separate,final_df3)
###
df_merge <- merge(df_filled, final_df4, by = 'sseqid_2', all.x = T)
write.csv(df_merge, "CGJ_MAGsCombindUnmapped_ILA_LAA_result.csv",row.names = F)
# unique(df_merge$headNames)
target_heads <- c("fldI","FldB_FldC","fldH")
ids_with_all_heads <- df_merge %>%
  group_by(ID) %>%
  filter(all(target_heads %in% headNames)) %>%
  distinct(ID) %>%
  pull(ID)
df_target_heads <- df_merge %>% filter(ID %in% ids_with_all_heads)
####
CGJ_MAGsCombindUnmapped_taxonomy <- read.csv("CGJ_MAGsCombindUnmapped_dRep_gtdbtk.bac120.summary.tsv",
                                             header = T, sep = "\t", stringsAsFactors = FALSE)
CGJ_taxonomy_shot <- CGJ_MAGsCombindUnmapped_taxonomy[,c("user_genome","classification")]
df_target_Tax <- merge(df_target_heads,CGJ_taxonomy_shot, by.x = 'ID',
                       by.y = 'user_genome', all.x = T)
write.csv(df_target_Tax, "CGJ_target_Tax_ILA_LAA_result.csv",row.names = F)

#####
##### 检查Seq_ID列是否存在跨越2个Bin出现重复的情况，如果没有的话就不用在每个序列前面加Bin名字了
#####
inconsistent_ids <- df_merge %>%
  group_by(Seq_ID) %>%
  filter(n_distinct(ID) > 1) %>% #checks if multiple distinct IDs appear in the group
  distinct(Seq_ID)
inconsistent_ids %>%
  group_by(Seq_ID, qseqid) %>%
  count(headNames) %>%
  filter(n == 1) %>%  # 'n' is the default column for counts in 'count()'
  ungroup() -> inconsistent_idsbins
df_mergebins <- df_merge %>%
  filter(!qseqid %in% inconsistent_idsbins$qseqid)
# length(unique(df_merge$Seq_ID))
#####
##### 检查Seq_ID列是否存在对应不同headNames的情况
#####
inconsistent_ids2 <- df_merge %>%
  group_by(Seq_ID) %>%
  filter(n_distinct(headNames) > 1) %>% #checks if multiple distinct IDs appear in the group
  distinct(Seq_ID)
##### 以bitscore最高值筛选seq_ID列最优注释结果
df_mergebinsheadnames <- df_mergebins %>%
  dplyr::filter(Seq_ID %in% inconsistent_ids2$Seq_ID)
df_mergebinsheadnames2 <- df_mergebins %>%
  dplyr::filter(!Seq_ID %in% inconsistent_ids2$Seq_ID)
# write.csv(df_mergebinsheadnames, "df_mergebinsheadnames_in.csv",row.names = F)
df_mergebinsheadnames2 <- df_mergebinsheadnames %>%
  dplyr::group_by(Seq_ID) %>%
  dplyr::filter(bitscore == max(bitscore, na.rm = TRUE)) %>%  # Filters rows with max bitscore within each group
  dplyr::ungroup()  # Remove the grouping structure after filtering
# write.csv(df_mergebinsheadnames2, "df_mergebinsheadnames_in2.csv",row.names = F)
# 这两个是bug? k141_83736_2 k141_2308_6
table(duplicated(df_mergebinsheadnames2$Seq_ID))
View(df_mergebinsheadnames2[duplicated(df_mergebinsheadnames2$Seq_ID),])
dim(df_mergebinsheadnames2)
# 删除这两个seq_id的bug，排除同一条seq_id对应2个headnames的情况,同时上一步删除了跨Bins的seq_id，所以结果clean
df_mergebinsheadnames_F <- df_mergebinsheadnames2 %>%
  dplyr::filter(!Seq_ID %in% c("k141_83736_2", "k141_2308_6"))
dim(df_mergebinsheadnames_F)
dim(df_mergebinsheadnames2)
df_mergebinsheadnamesSelect <- rbind(df_mergebinsheadnames_F, df_mergebinsheadnames2)
write.csv(df_mergebinsheadnamesSelect[,c('ID','Seq_ID')], "AllBins_ILA_LAA_SeqID.csv",row.names = F)
##
##
##
##
##
import pandas as pd
import re
import os
# This codes is for Python 2.7
# 用于从使用R脚本（R脚本处理：blastp对比MAGs中的序列）的结果，提取prodigal fna序列用于建立index计算目标蛋白的TPM
# Set the working directory
os.chdir(r"/home/u2015038/metagenome/ProdigalAllbins609/fna")

# Load your CSV or TSV
df = pd.read_csv(r'/home/u2015038/metagenome/ProdigalAllbins609/fna/AllBins_ILA_LAA_SeqID.csv')  # Use sep='\t' if it's a TSV

# Create a mapping from ID to set of Seq_IDs
id_to_seqs = dict(df.groupby('ID')['Seq_ID'].apply(set))

# Store matched records
matched_records = []

# Process each file
for file_id, seq_ids in id_to_seqs.items():
    fasta_path = '%s.fna' % file_id  # String formatting for Python 2.7

    if not os.path.exists(fasta_path):
        print "File not found:", fasta_path
        continue

    with open(fasta_path, 'r') as f:
        data = f.read()

    # Split FASTA records
    records = re.split(r'(?<=\n)>', data)
    records[0] = records[0].lstrip('>')  # Remove leading '>' from first record

    for rec in records:
        header, seq = rec.split('\n', 1)
        seq_id = header.split()[0]  # Grab first word from header (e.g., "k141_12345")

        if seq_id in seq_ids:
            matched_records.append('>%s\n%s\n' % (header, seq.strip()))  # String formatting for Python 2.7

# Save to output file (optional)
with open("filtered_sequences.fna", "w") as out:
    out.writelines(matched_records)

# 用提取出来的fna序列建立index，/home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/index/AllBins_ILA_LAA_SeqIDfiltered_sequences
bwa-mem2 index -p /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/index/AllBins_ILA_LAA_SeqIDfiltered_sequences \
    /home/u2015038/metagenome/ILA_IA_combind/AllBins_ILA_LAA_SeqIDfiltered_sequences.fna
# 运行TPM计算
for i in `ls /home/u2015038/metagenome/PRJNA429990`; do \
    bwa-mem2 mem -t 12 /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/index/AllBins_ILA_LAA_SeqIDfiltered_sequences \
    /home/u2015038/metagenome/PRJNA429990/${i}/${i}_1.fastq.gz /home/u2015038/metagenome/PRJNA429990/${i}/${i}_2.fastq.gz | \
    samtools view -Sb | \
    samtools sort -@ 12 -O BAM -o /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/sortbam/${i}.sort.bam; \
done
# 计算TPM
source ~/.bashrc
conda activate biobakery4
for i in `ls /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/sortbam | awk -F '\.' '{print $1}'`
do
  samtools index -@ 12 /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/sortbam/${i}.sort.bam -o /home/u2015038/metagenome/ILA_IA_combind/AllBinsdRep_ILA_IA_TPM/sortbam/${i}.sort.bam.bai
done
---------------------------
sed -i "1 i GeneID\t\length\tmapped_read\tunmapped_read" *.tsv
---------------------------
python Samtools_caculation_of_TPM.py ./
--------------------------- # Samtools_caculation_of_TPM.py
# Samtools_caculation_of_TPM.py
# -*- coding: utf-8 -*-
import argparse
import os
import pandas as pd

# Define the function to compute TPM count
def TPMcount(input_file, output_file):
    table1 = pd.read_table(input_file, index_col=0)
    table1 = table1[table1.index != "*"]  # Remove rows with index '*'
    table1["Reads/Length"] = table1['mapped_read'] / table1['length']
    SUM_GMUhyj = table1["Reads/Length"].sum()
    table1["TPM"] = table1['Reads/Length'] / SUM_GMUhyj * 1e6
    result = table1[["Reads/Length", "TPM"]]
    print('Processed {}, SUM_GMUhyj = {}'.format(input_file, SUM_GMUhyj))
    result.to_csv(output_file, index=True, sep="\t")

# Function to process files matching the specific pattern
def process_files_matching_pattern(folder_path, output_dir):
    # Ensure the folder path ends with "/"
    if not folder_path.endswith("/"):
        folder_path = folder_path + "/"

    # Define the pattern to match files ending with _TPM.tsv
    pattern = '_TPM.tsv'

    # Ensure output directory exists, if not create it
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Debugging: Print folder path
    print("Looking for files in folder: {}".format(folder_path))

    # Iterate through all files in the folder
    found_file = False  # Variable to check if any matching files are found
    for filename in os.listdir(folder_path):
        print("Found file: {}".format(filename))   # Debugging: Print each filename found in the folder

        # Process files that end with the specified pattern (_TPM.tsv)
        if filename.endswith(pattern):
            found_file = True
            input_file = os.path.join(folder_path, filename)

            # Remove .tsv from the filename and append _TMP
            output_filename = filename.replace('.tsv', '_TPM.tsv')
            output_file = os.path.join(output_dir, output_filename)

            # Process the file
            TPMcount(input_file, output_file)

    # Check if no matching file was found
    if not found_file:
        print("No files matching '*{}' found in the folder.".format(pattern))

# Main function to accept command line arguments and process files
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Batch TPM count processing')
    parser.add_argument('OperaPath', help='Path containing your input files')
    args = parser.parse_args()

    OperaPath = args.OperaPath

    # Define the result directory
    result_dir = os.path.join(OperaPath, 'result')

    # Call the processing function
    process_files_matching_pattern(OperaPath, result_dir)

if __name__ == "__main__":
    print("Script is running...")  # Debugging: Confirm that the script starts

    parser = argparse.ArgumentParser(description='Batch TPM count processing')
    parser.add_argument('OperaPath', help='Path containing your input files')
    args = parser.parse_args()

    OperaPath = args.OperaPath

    # Define the result directory
    result_dir = os.path.join(OperaPath, 'result')

    # Call the processing function
    process_files_matching_pattern(OperaPath, result_dir)

if __name__ == "__main__":
    print("Script is running...")  # Debugging: Confirm that the script starts

    parser = argparse.ArgumentParser(description='Batch TPM count processing')
    parser.add_argument('OperaPath', help='Path containing your input files')
    args = parser.parse_args()

    OperaPath = args.OperaPath

    # Define the result directory
    result_dir = os.path.join(OperaPath, 'result')

    # Call the processing function
    process_files_matching_pattern(OperaPath, result_dir)
# Combine all the *_TPM_TPM.tsv files into one summary file
setwd("C:/Users/Rainjie/Desktop/Temp_files/AllBins/TPM/result/")
tsv_files_TMP <- list.files(pattern = "_ILAIAA.sort_TPM_TPM.tsv", full.names = TRUE)
combined_df_TMP <- lapply(tsv_files_TMP, function(file) {
  df <- read.csv(file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, sep = '\t', row.names = 1)
  sample_id <- gsub("(_ILAIAA.sort_TPM_TPM.tsv)$", "", basename(file))
  colnames(df) <- paste(sample_id, colnames(df), sep = '_')
  return(df)
})
sample_ids_TPM <- gsub("(_ILAIAA.sort_TPM_TPM.tsv)$", "", basename(tsv_files_TMP))
names(combined_df_TMP) <- sample_ids_TPM
####
keys <- sample_ids_TPM
processed_list <- lapply(keys, function(key) {
  temp_df <- combined_df_TMP[[key]][, 2, drop = FALSE]
  temp_df$Row.names <- rownames(temp_df)
  return(temp_df)
})
merged_result <- Reduce(function(x, y) merge(x, y, by = "Row.names"), processed_list)
write.csv(merged_result,'CGJ_ILAAIAA_TMP_summary2.csv',row.names = F)
--------------------------------------------Volcanoplots.R
####################### Use for data analysis for TPM further analysis Volcano plots & heatmap
####################### Use for data analysis for TPM further analysis Volcano plots & heatmap
####################### Use for data analysis for TPM further analysis Volcano plots & heatmap
####################### Use for data analysis for TPM further analysis Volcano plots & heatmap
####################### Use for data analysis for TPM further analysis Volcano plots & heatmap
####################### Orignal R stript is `CGJ_MAGsCombindUnmapped_FldB_FldC_火山图.R`
library(tidyverse)
library(ggrepel)
library(limma)
setwd("C:/Users/Rainjie/Desktop/Allbinsmetadata")
MAGsCombindUnmapped_ILA_LAA <- read.csv('AllBins_ILA_LAA_result.csv',sep = ',', stringsAsFactors = F)
ILA_LAA_TPM <- read.csv('AllBins_ILAAIAA_TMP_summary2.csv',sep = ',', stringsAsFactors = F, check.names=FALSE)
MAGsCombindUnmapped_ILA_LAA_TPM <- merge(MAGsCombindUnmapped_ILA_LAA, ILA_LAA_TPM,
                                         by.x = "Seq_ID", by.y = "Row.names",all.x = T)
ILA_LAA_TPM_input <- column_to_rownames(ILA_LAA_TPM, var = 'Row.names')
CGJ_group <- read.csv('Allbinsmetadata.csv', sep = ',', stringsAsFactors = F, check.names = F)
ILA_LAA_TPM_inputS <- ILA_LAA_TPM_input[,CGJ_group$run_accession]
expr_data = log2(ILA_LAA_TPM_inputS)
expr_data[expr_data == -Inf] = 0
#
design <- model.matrix(~0 + factor(CGJ_group$Groups))
colnames(design) <- levels(factor(CGJ_group$Groups))
rownames(design) <- colnames(expr_data)
contrast.matrix <- makeContrasts(Disease-Normal,levels = design)
#
fit <- lmFit(expr_data,design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
DEG <- topTable(fit2, coef = 1,n = Inf,sort.by="logFC")
DEG <- na.omit(DEG)
DEGs_data <- DEG%>%
  mutate(t = NULL,AveExpr=NULL,B=NULL)%>%
  dplyr::rename(P.adj = adj.P.Val)%>%
  mutate(Direction = if_else(P.adj > 0.05, "NS",
                             if_else(logFC > 1,"UP",
                                     if_else(logFC < -1, "DOWN","NS"))))
DEGs_data -> res1
colnames(res1) <- c('log2FoldChange','pvalue',"P.adj","Direction")
res1_up <- res1[which(res1$log2FoldChange >= 1 & res1$P.adj < 0.05),]
res1_down <- res1[which(res1$log2FoldChange <= -1 & res1$P.adj < 0.05),]
genes <- res1
data <- subset(genes, P.adj < 5e-2 & abs(genes$log2FoldChange) >= 1)
AllBins_ILA_LAA_SeqID <- read.csv('AllBins_ILA_LAA_SeqID.csv', sep = ',', stringsAsFactors = F)
MAGsCombindUnmapped_ILA_LAAS <- base::subset(MAGsCombindUnmapped_ILA_LAA, Seq_ID %in% AllBins_ILA_LAA_SeqID$Seq_ID)
# setdiff(MAGsCombindUnmapped_ILA_LAA$Seq_ID, MAGsCombindUnmapped_ILA_LAAS$Seq_ID)
# "k141_2308_6"  "k141_83736_2" not in AllBins_ILA_LAA_SeqID.csv
MAGsCombindUnmapped_ILA_LAASF <- MAGsCombindUnmapped_ILA_LAAS[,c("qseqid", "ID", "Seq_ID", "sseqid_3.x", "pident", "length", "mismatch", "gapopen", "qstart",
                                                                 "qend", "sstart", "send", "evalue", "bitscore", "Tryptophan_metabolism",
                                                                 "sseqid_3.y", "headNames")]
MAGsCombindUnmapped_ILA_LAASF2 <- MAGsCombindUnmapped_ILA_LAASF[!duplicated(MAGsCombindUnmapped_ILA_LAASF$Seq_ID),]
table(duplicated(row.names(data)))
table(duplicated(row.names(ILA_LAA_TPM_inputS)))
table(duplicated(MAGsCombindUnmapped_ILA_LAASF2$Seq_ID))
data_Annotation <- base::merge(data, MAGsCombindUnmapped_ILA_LAASF2, by.x = 0, by.y = 'Seq_ID', all.x = T)
table(duplicated(data_Annotation$Row.names))
data_AnnotationTPM <- base::merge(data_Annotation, ILA_LAA_TPM_inputS, by.x = 'Row.names', by.y = 0, all.x = T)
write.csv(data_AnnotationTPM, 'AllBins609_AnnotationTPM.csv', row.names = F)
###
setwd("C:/Users/Rainjie/Desktop/Allbinsmetadata/GTDBTK")
AllBinsgtdbtk.ar53.summary <- read.csv('AllBinsgtdbtk.ar53.summary.tsv', sep = '\t', check.names = F, stringsAsFactors = F)
AllBinsgtdbtk.bac120.summary <- read.csv('AllBinsgtdbtk.bac120.summary.tsv', sep = '\t', check.names = F, stringsAsFactors = F)
AllbinsTax <- rbind(AllBinsgtdbtk.ar53.summary, AllBinsgtdbtk.bac120.summary)
AllbinsTax2 <- AllbinsTax[, c("user_genome", "classification")]
c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species") -> classification
AllbinsTax2 <- tidyr::separate(AllbinsTax2, classification, into = classification, remove = F, sep = ';')
write.csv(AllbinsTax2, 'AllbinsTaxGTDBTK2.csv', row.names = F)
# AllbinsTaxS <- AllbinsTax[,CGJ_group$run_accession]

# 手动修改了下data$Direction列的注释，后面就不会产生那么多不需要的标记
data2 <- read.csv('log2FoldChange_data.csv',row.names = 1)
p <- ggplot(genes, aes(log2FoldChange, -log10(pvalue))) +
  geom_point(aes(size= -log10(pvalue), color = -log10(pvalue))) +
  theme_bw() +
  scale_color_gradientn(values = seq(0,1,0.2),
                        colours = c("#7B7B7C","#28A8DE","#FFF300","#F3835E","#EF5A29")) +
  scale_size_continuous(range = c(1,3)) +
  labs(x="log2 (fold change)",y="-log10 (q-value)") +
  geom_hline(yintercept = -log10(0.05), lty=3,col="grey",lwd=0.6) +
  geom_vline(xintercept = c(-1, 1), lty=3,col="grey",lwd=0.6) +
  theme(legend.position = "none",
        panel.grid=element_blank(),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 8)) +
  geom_text_repel(data = data2,
                  aes(label = Direction),
                  size = 2,max.overlaps = 100,
                  box.padding = unit(0.35, "lines"),
                  point.padding = unit(0.3, "lines"))
p
save(list = ls(),file = 'CGJ_MAGsCombindUnmapped_FldB_FldC_Volcanoplots.Rdata')
pdf("CGJ_MAGsCombindUnmapped_FldB_FldC_Volcanoplots.pdf", width = 8, height = 10)
print(p)
dev.off()
###
###
### heatmap
###
###
library(pheatmap)
ILA_LAA_TPM_input -> ILA_LAA_TPM_inputforheatmap
ILA_LAA_TPM_inputforheatmapSel <- ILA_LAA_TPM_inputforheatmap[row.names(data),]
CGJ_group_sorted <- CGJ_group %>%
  arrange(Groups)
CGJ_group_sorted$Groups <- as.factor(CGJ_group_sorted$Groups)
CGJ_group_sorted$Sample <- paste0(CGJ_group_sorted$Sample,"_TPM")
CGJ_group_sorted <- column_to_rownames(CGJ_group_sorted, var = 'Sample')
# CGJ_group_sorted$Sample
ILA_LAA_TPM_inputforheatmapSel_sort <- ILA_LAA_TPM_inputforheatmapSel[,row.name(CGJ_group_sorted)]
ILA_LAA_TPM_inputforheatmapSel_sort <- ILA_LAA_TPM_inputforheatmapSel_sort[c(row.names(res1_up),row.names(res1_down)),]
z_scores_scale <- scale(ILA_LAA_TPM_inputforheatmapSel_sort)
# write.csv(z_scores_scale, 'z_scores_scale.csv', row.names = T)
# Anotation rows
annotation_row <- read.csv('log2FoldChange_data_Anotation.csv',row.names = 1, header = T,check.names = F,
                           stringsAsFactors = F)
annotation_row <- annotation_row[,4,drop = FALSE]

ann_colors <- list(Groups = c(`DSS` ="#ff90a7",`DSS_F` = "#00c7bfff"))
bk = unique(c(seq(-2,2, length=100)))
pheatmap <- pheatmap(z_scores_scale,
                     breaks = bk,color = colorRampPalette(c("gray", "white", "navy"))(100),
                     cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
                     legend = TRUE ,
                     annotation_col = CGJ_group_sorted, annotation_row = annotation_row, annotation_colors = ann_colors,
                     width = 3, height = 2, fontsize = 5)
pdf("CGM_trytophymetabolish_protTMP_heatmap.pdf",width = 6, height = 5)
print(pheatmap)
dev.off()
-------------------------------------------------------------
library(tidyverse)
setwd("C:/Users/Rainjie/Desktop/Allbinsmetadata/CoverM")
options(scipen = 999)
#
tsv_files <- list.files(pattern = "\\.tsv$", full.names = TRUE)
combined_df <- lapply(tsv_files, function(file) {
  read.csv(file, header = T, sep = "\t",stringsAsFactors = FALSE,check.names = F)
})
#
sample_ids <- gsub("AllbinsdRepabundance_", "", gsub("(.tsv)$", "", basename(tsv_files)))
names(combined_df) <- sample_ids
#
merged_df <- Reduce(function(x, y) left_join(x, y, by = "Genome"), combined_df)
#
merged_df -> CGJ_MAGs111CoverM_RelAB
CGJ_group <- read.csv('C:/Users/Rainjie/Desktop/Allbinsmetadata/Allbinsmetadata.csv', sep = ',', stringsAsFactors = F, check.names = F)
CGJ_MAGs111CoverM_RelAB <- column_to_rownames(CGJ_MAGs111CoverM_RelAB, var = "Genome")
gsub("_1\\.fastq\\.gz Relative Abundance \\(\\%\\)", "", colnames(CGJ_MAGs111CoverM_RelAB)) -> colnames(CGJ_MAGs111CoverM_RelAB)
CGJ_Select <- CGJ_MAGs111CoverM_RelAB[,CGJ_group$run_accession]
###数据连用，用于MAGs的MicrobiotaProcess处理
CGJ_MAGs111_GTDB <- read.csv("C:/Users/Rainjie/Desktop/Allbinsmetadata/GTDBTK/AllbinsTaxGTDBTK.csv",row.names = 1,header = T,check.names = F,
                             stringsAsFactors = F, sep = ',')
CGJ_MAGs111_GTDB_Tax <- data.frame(RowName = rownames(CGJ_MAGs111_GTDB),
                                   Taxnomy = CGJ_MAGs111_GTDB[, 1])
CGJ_MAGs111_GTDB_Tax$Taxnomy <- gsub(";", "|", CGJ_MAGs111_GTDB_Tax$Taxnomy)

CGJ_MAGs111_GTDB_Tax <- CGJ_MAGs111_GTDB_Tax %>%
  column_to_rownames(var = "RowName")
CGJ_MAGs111CoverM_RelAB_Final <- merge(CGJ_Select, CGJ_MAGs111_GTDB_Tax, by =0)
CGJ_MAGs111CoverM_RelAB_Final$Taxnomy <- gsub("d__", "k__", CGJ_MAGs111CoverM_RelAB_Final$Taxnomy)
write.table(CGJ_MAGs111CoverM_RelAB_Final, 'AllBinsCoverM_RelAB_Final.tsv', row.names = F, sep = '\t')
###数据连用，用于MAGs的MicrobiotaProcess处理
CGJ_MAGs111_GTDB <- read.csv("C:/Users/Rainjie/Desktop/Allbinsmetadata/GTDBTK/AllbinsTaxGTDBTK.csv",row.names = 1,header = T,check.names = F,
                             stringsAsFactors = F, sep = ',')
CGJ_MAGs111_GTDB_Tax <- data.frame(RowName = rownames(CGJ_MAGs111_GTDB),
                                   Taxnomy = CGJ_MAGs111_GTDB[, 1])
CGJ_MAGs111_GTDB_Tax$Taxnomy <- gsub(";", "|", CGJ_MAGs111_GTDB_Tax$Taxnomy)

CGJ_MAGs111_GTDB_Tax <- CGJ_MAGs111_GTDB_Tax %>%
  column_to_rownames(var = "RowName")
CGJ_MAGs111CoverM_RelAB_Final <- merge(CGJ_Select, CGJ_MAGs111_GTDB_Tax, by =0)
CGJ_MAGs111CoverM_RelAB_Final$Taxnomy <- gsub("d__", "k__", CGJ_MAGs111CoverM_RelAB_Final$Taxnomy)
colnames(CGJ_MAGs111CoverM_RelAB_Final) <- gsub("\\.fq.gz Relative Abundance \\(\\%\\)", "",
                                                colnames(CGJ_MAGs111CoverM_RelAB_Final))
write.table(CGJ_MAGs111CoverM_RelAB_Final, 'AllBinsCoverM_RelAB_Final.tsv', row.names = F, sep = '\t')
#
#
#
mpseMGS <- mp_import_metaphlan("AllBinsCoverM_RelAB_Final2.tsv", linenum=1)
colnames(mpseMGS) <- mpseMGS %>% mp_extract_sample %>% pull(2)
sample.da <- read.csv('Allbinsmetadata.csv')
mpseMGS %<>% left_join(sample.da, by=c("Sample"="sample_id"))
mpseMGS
mpseMGS %<>% mp_cal_alpha(
  .abundance = Abundance,
  force = TRUE
)
p <- mpseMGS %>% mp_plot_alpha(
  .group = Group,
  .alpha = c(Observe, Shannon, Pielou)
) +
  scale_color_manual(values = c('#ff90a7', '#00c7bfff')) +
  scale_fill_manual(values = c('#ff90a7', '#00c7bfff')) +
  theme(legend.position = "none")
p
pdf('16.CGJ_MAGs111_rarefactionCurve.pdf',width = 10,height = 8)
print(p)
dev.off()
#
mpseMGS %<>% mp_adonis(
  .abundance = Abundance,
  .formula = ~ Group,
  distmethod = "bray",
  permutation = 9999,
  action = "add"
)
# the result can be extracted with mp_extract_internal_attr
mpseMGS %>% mp_extract_internal_attr(name = adonis) %>% mp_fortify()
# Different analysis in MGS level
mpseMGS %<>%
  mp_diff_analysis(
    .abundance = Abundance,
    force = TRUE,
    relative = FALSE,
    .group = Group,
    filter.p = "pvalue"
  )
library(forcats)
library(ggtree)
library(ggstar)
trda <- mpseMGS %>% mp_extract_tree()
p <- ggtree(trda, layout = 'radial') +
  geom_tiplab(size = 1.8, offset = 11) +
  geom_hilight(
    data = td_filter(nodeClass == 'Phylum'),
    mapping = aes(
      node = node,
      fill = label
    )
  )
p2 <- p +
  ggnewscale::new_scale_fill() +
  ggtreeExtra::geom_fruit(
    data = td_unnest(AbundanceBySample, names_repair=tidyr::tidyr_legacy),
    geom = geom_star,
    mapping = aes(
      x = fct_reorder(Sample, Group, .fun=min),
      size = Abundance,
      fill = Group,
      subset = Abundance > 0
    ),
    starshape = 13,
    offset = 0.02,
    pwidth = 1,
    grid.params = list(linetype=2)
  ) +
  scale_size_continuous(name="Relative Abundance (%)",range = c(1, 3)) +
  scale_fill_manual(values = c('#ff90a7', '#00c7bfff'))
p3 <- p2 +
  ggnewscale::new_scale("fill") +
  ggtreeExtra::geom_fruit(
    geom = geom_col,
    mapping = aes(
      x = LDAmean,
      fill = Sign_Group,
      subset = !is.na(LDAmean)
    ),
    orientation = "y",
    offset = .05,
    pwidth = 0.5,
    width = 0.5, # the parameter of geom_col
    axis.params = list(axis = "x",
                       title = "Log10(LDA)",
                       title.height = 0.001,
                       title.size = 2,
                       text.size = 1.8,
                       vjust = 1),
    grid.params = list(linetype = 1)
  ) +
  ggnewscale::new_scale("size") +
  geom_point(
    data=td_filter(!is.na(Sign_Group)),
    mapping = aes(size = -log10(pvalue),
                  fill = Sign_Group
    ),
    shape = 21
  ) +
  scale_size_continuous(range=c(0.5, 3)) +
  scale_fill_manual(values=c('#ff90a7', '#00c7bfff')) +
  theme(
    legend.key.height = unit(0.3, "cm"),
    legend.key.width = unit(0.3, "cm"),
    legend.spacing.y = unit(0.02, "cm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 9),
  )
p3
pdf('15.CGJ_MAGs111_RelativeAbundance_Biomarker.pdf',width = 11,height = 10)
print(p3)
dev.off()



deT <- mpseMGS %>% mp_extract_tree() %>% dplyr::filter(!is.na(Sign_Group) & isTip, keep.td=F) %>% dplyr::pull(label)
mpseMGS %>% mp_extract_abundance(taxa.class="OTU") %>%
  dplyr::filter(label %in% deT) %>%
  tidyr::unnest(AbundanceBySample) %>%
  ggplot(mapping=aes(x=Group, y=Abundance, fill=Group)) +
  geom_boxplot() +
  facet_wrap(facets = vars(label), nrow = 1, scales = "free", strip.position = "right") +
  ggsignif::geom_signif(comparisons=list(c("DSS_F", "DSS"))) +
  scale_fill_manual(values=c('#ff90a7', '#00c7bfff'), guide="none") +
  labs(x=NULL, y="relative abundance (%)") -> p4
p4
pdf('16.CGJ_MAGs111_RelativeAbundance_BiomarkerBoxplots.pdf',width = 12,height =5)
print(p4)
dev.off()
"""),
    # AllBins_ILA_LAA_forBlastPresult-20250922.R (line 1)
    "blast-r": ("Original project-specific R joins and diagnostics", r"""library(tidyverse)
setwd("C:/Users/Rainjie/Desktop/Temp_files/AllBins/AllBinsdRep_ILA_IA_combind")
tsv_files <- list.files(pattern = "\\.tsv$", full.names = TRUE)
col_names <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
               "qstart", "qend", "sstart", "send", "evalue", "bitscore")

# Combine all .tsv files as list of data.frames
combined_df <- lapply(tsv_files, function(file) {
  read.table(file, header = FALSE, sep = "\t", col.names = col_names, stringsAsFactors = FALSE)
})

# Name each list element using sample ID
sample_ids <- gsub("(_ILA_LA_prot_result.tsv)$", "", basename(tsv_files))
names(combined_df) <- sample_ids

# Prefix each qseqid with its corresponding sample ID
combined_df <- Map(function(df, id) {
  df$qseqid <- paste(id, df$qseqid, sep = "_")
  return(df)
}, combined_df, names(combined_df))

# Merge into one data.frame
final_df <- dplyr::bind_rows(combined_df)
# EDU39251.1 == Permease
# EDU39252.1 == fldL
# EDU39253.1 == fldA
# EDU39254.1 == fldI
# EDU39255.1 == fldB
# EDU39256.1 == fldC
# EDU39257.1 == acdA
# EDU39258.1 == etfB
# EDU39259.1 == etfA
# EDU39260.1 == `315`
# EDU39261.1 == fldH
final_df$Tryptophan_metabolism <- coalesce(
  recode(final_df$sseqid,
         "EDU39251.1" = "Permease",
         "EDU39252.1" = "fldL",
         "EDU39253.1" = "fldA",
         "EDU39254.1" = "fldI",
         "EDU39255.1" = "fldB",
         "EDU39256.1" = "fldC",
         "EDU39257.1" = "acdA",
         "EDU39258.1" = "etfB",
         "EDU39259.1" = "etfA",
         "EDU39260.1" = "315",
         "EDU39261.1" = "fldH"),
  final_df$sseqid  # fallback if not matched
)
# write.csv(final_df, "CGJ_MAGsCombindUnmapped_CLOSPO_FldB_FldC_BlastCombind_result.csv",row.names = F)

####
####
####
####
####
# prefix <- sub("_(k141_.*)", "", final_df$qseqid)
# suffix <- sub(".*_(k141_.*)", "\\1", final_df$qseqid)
# df1 <- final_df %>%
#   separate(qseqid, into = c("ID", "Seq_ID"), sep = "_(?=k141)", remove = FALSE) %>%
#   separate(sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|", fill = "left", remove = FALSE)
final_df -> df
df_filled <- df %>%
  separate(
    sseqid,
    into = c("sseqid_1", "sseqid_2", "sseqid_3"),
    sep = "\\|",
    fill = "left"
  ) %>%
  rowwise() %>%
  mutate(
    # Find the last non-NA value in the row (from right to left)
    fill_val = coalesce(sseqid_3, sseqid_2, sseqid_1),

    sseqid_1 = if_else(is.na(sseqid_1), fill_val, sseqid_1),
    sseqid_2 = if_else(is.na(sseqid_2), fill_val, sseqid_2),
    sseqid_3 = if_else(is.na(sseqid_3), fill_val, sseqid_3)
  ) %>%
  select(-fill_val) %>%
  ungroup()
df_filled <- df_filled %>% separate(qseqid, into = c("ID", "Seq_ID"), sep = "_(?=k\\d+)", remove = FALSE)
####
# acdA_headNames <- read.csv('acdA_headNames.tsv',sep = "\t", col.names = c('sseqid'))
# acdA_headNames <- separate(acdA_headNames, sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|") %>%
#   select(-sseqid_1)
# tsv_files2 <- list.files(pattern = "acdA_headNames.tsv$", full.names = TRUE)
# head_ids <- gsub("(_headNames.tsv)$", "", basename(tsv_files2))
# acdA_headNames$headNames <- head_ids
####
setwd("C:/Users/Rainjie/Desktop/Temp_files/AllBins/Prot_Headnames")
tsv_files2 <- list.files(pattern = "\\.tsv$", full.names = TRUE)
combined_df2 <- lapply(tsv_files2, function(file) {
  read.table(file, header = FALSE, sep = "\t", stringsAsFactors = FALSE, col.names = c('sseqid'))
})
head_ids <- gsub("(_headNames.tsv)$", "", basename(tsv_files2))
names(combined_df2) <- head_ids
###
combined_df2 <- Map(function(df, id) {
  df$headNames <- id   # <- use the specific `id`, not the whole vector
  df
}, combined_df2, head_ids)
final_df2 <- dplyr::bind_rows(combined_df2)
final_df2 -> final_df3
final_df3 <- separate(final_df2, sseqid, into = c("sseqid_1", "sseqid_2", "sseqid_3"), sep = "\\|") %>%
  select(-sseqid_1)
CLOSPO_00306_316 <- read.csv('C_sporogenes_15579_CLOSPO_00306_316_headNames.tsv',header = FALSE, sep = "\t", stringsAsFactors = FALSE, col.names = c('sseqid'))
CLOSPO_00306_316_separate <- CLOSPO_00306_316 %>%
  mutate(
    accession = sub(" .*", "", sseqid),
    description = sub("^[^ ]+ ", "", sseqid)
  )
CLOSPO_00306_316_separate$accession <- gsub(">", "", CLOSPO_00306_316_separate$accession)
CLOSPO_00306_316_separate$CLOSPO_Tryptophan_metabolism <- coalesce(
  recode(CLOSPO_00306_316_separate$accession,
         "EDU39251.1" = "Permease",
         "EDU39252.1" = "fldL",
         "EDU39253.1" = "fldA",
         "EDU39254.1" = "fldI",
         "EDU39255.1" = "fldB",
         "EDU39256.1" = "fldC",
         "EDU39257.1" = "acdA",
         "EDU39258.1" = "etfB",
         "EDU39259.1" = "etfA",
         "EDU39260.1" = "315",
         "EDU39261.1" = "fldH"),
  CLOSPO_00306_316_separate$accession  # fallback if not matched
)
CLOSPO_00306_316_separate$sseqid <- NULL
colnames(CLOSPO_00306_316_separate) <- colnames(final_df3)
final_df4 <- rbind(CLOSPO_00306_316_separate,final_df3)
###
df_merge <- merge(df_filled, final_df4, by = 'sseqid_2', all.x = T)
write.csv(df_merge, "CGJ_MAGsCombindUnmapped_ILA_LAA_result.csv",row.names = F)
# unique(df_merge$headNames)
target_heads <- c("fldI","FldB_FldC","fldH")
ids_with_all_heads <- df_merge %>%
  group_by(ID) %>%
  filter(all(target_heads %in% headNames)) %>%
  distinct(ID) %>%
  pull(ID)
df_target_heads <- df_merge %>% filter(ID %in% ids_with_all_heads)
####
CGJ_MAGsCombindUnmapped_taxonomy <- read.csv("CGJ_MAGsCombindUnmapped_dRep_gtdbtk.bac120.summary.tsv",
                                             header = T, sep = "\t", stringsAsFactors = FALSE)
CGJ_taxonomy_shot <- CGJ_MAGsCombindUnmapped_taxonomy[,c("user_genome","classification")]
df_target_Tax <- merge(df_target_heads,CGJ_taxonomy_shot, by.x = 'ID',
                       by.y = 'user_genome', all.x = T)
write.csv(df_target_Tax, "AllBins_ILA_LAA_result.csv",row.names = F)

#####
##### 检查Seq_ID列是否存在跨越2个Bin出现重复的情况，如果没有的话就不用在每个序列前面加Bin名字了
#####
inconsistent_ids <- df_merge %>%
  group_by(Seq_ID) %>%
  filter(n_distinct(ID) > 1) %>% #checks if multiple distinct IDs appear in the group
  distinct(Seq_ID)
inconsistent_ids %>%
  group_by(Seq_ID, qseqid) %>%
  count(headNames) %>%
  filter(n == 1) %>%  # 'n' is the default column for counts in 'count()'
  ungroup() -> inconsistent_idsbins
df_mergebins <- df_merge %>%
  filter(!qseqid %in% inconsistent_idsbins$qseqid)
# length(unique(df_merge$Seq_ID))
#####
##### 检查Seq_ID列是否存在对应不同headNames的情况
#####
inconsistent_ids2 <- df_merge %>%
  group_by(Seq_ID) %>%
  filter(n_distinct(headNames) > 1) %>% #checks if multiple distinct IDs appear in the group
  distinct(Seq_ID)
##### 以bitscore最高值筛选seq_ID列最优注释结果
df_mergebinsheadnames <- df_mergebins %>%
  dplyr::filter(Seq_ID %in% inconsistent_ids2$Seq_ID)
df_mergebinsheadnames2 <- df_mergebins %>%
  dplyr::filter(!Seq_ID %in% inconsistent_ids2$Seq_ID)
# write.csv(df_mergebinsheadnames, "df_mergebinsheadnames_in.csv",row.names = F)
df_mergebinsheadnames2 <- df_mergebinsheadnames %>%
  dplyr::group_by(Seq_ID) %>%
  dplyr::filter(bitscore == max(bitscore, na.rm = TRUE)) %>%  # Filters rows with max bitscore within each group
  dplyr::ungroup()  # Remove the grouping structure after filtering
# write.csv(df_mergebinsheadnames2, "df_mergebinsheadnames_in2.csv",row.names = F)
# 这两个是bug? k141_83736_2 k141_2308_6
table(duplicated(df_mergebinsheadnames2$Seq_ID))
View(df_mergebinsheadnames2[duplicated(df_mergebinsheadnames2$Seq_ID),])
dim(df_mergebinsheadnames2)
# 删除这两个seq_id的bug
df_mergebinsheadnames_F <- df_mergebinsheadnames2 %>%
  dplyr::filter(!Seq_ID %in% c("k141_83736_2", "k141_2308_6"))
dim(df_mergebinsheadnames_F)
dim(df_mergebinsheadnames2)
df_mergebinsheadnamesSelect <- rbind(df_mergebinsheadnames_F, df_mergebinsheadnames2)
write.csv(df_mergebinsheadnamesSelect[,c('ID','Seq_ID')], "AllBins_ILA_LAA_SeqID.csv",row.names = F)
"""),
    # TPM计算/MAGsTPM.sh (line 1)
    "mag-tpm": ("MAG abundance shell workflow", r"""#!/bin/bash
#SBATCH --job-name=MAGs_pipeline
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=12
#SBATCH --error=/home/u2015038/TMP/MAGs_pipeline_%J.err.log
#SBATCH --output=/home/u2015038/TMP/MAGs_pipeline_%J.out.log

# Load necessary environments
source ~/.bashrc
mamba activate biobakery4

# Step 1: Build Bowtie index
echo "Building Bowtie index..."
bowtie2-build /home/u2015038/CGJ_analysis/CGJ_MAGs111_Prodigal.fna /home/u2015038/CGJ_analysis/bowtie2_index/CGJ_MAGs111_rename_index/CGJ_MAGs111_rename_index

# Step 2: Build sam files for Bowtie alignment
echo "Building sam files..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    bowtie2 -p 12 -x /home/u2015038/CGJ_analysis/bowtie2_index/CGJ_MAGs111_rename_index/CGJ_MAGs111_rename_index \
    -1 /home/u2015038/LT-20240801-1-10/raw_data/${i}_1.fq.gz \
    -2 /home/u2015038/LT-20240801-1-10/raw_data/${i}_2.fq.gz \
    -S /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/${i}_MAGs.sam | \
    samtools view -@16 -Sb -o /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}_MAGs.bam
done

# Step 3: Convert sam files to bam files
echo "Converting sam to bam..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    samtools view -b /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/${i}.sam \
    -o /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}.bam
done

# Step 4: Sort bam files
echo "Sorting bam files..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    samtools sort -@8 /home/u2015038/CGJ_analysis/CGJ_MAGs_CombindUnmappedReads_ILAIAA_TPM/Bam_files/${i}_ILAIAA.bam \
    -o /home/u2015038/CGJ_analysis/CGJ_MAGs_CombindUnmappedReads_ILAIAA_TPM/Bam_files/${i}_ILAIAA.sort.bam
done

# Step 5: Calculate sequencing depth
echo "Calculating sequencing depth..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    jgi_summarize_bam_contig_depths /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}.sort.bam \
    --outputDepth /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/Depth/${i}_MAGs111.depth.tsv
done

# Step 6.1: Index BAM files
echo "Indexing BAM files..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    samtools index -@ 8 /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}.sort.bam \
    -o /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}.sort.bam.bai
done

# Step 6.2: Calculate TPM results
echo "Calculating TPM..."
for i in `ls /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111 | grep 'sam' | awk -F '\.sam' '{print $1}'`; do
    samtools idxstats -@ 8 /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/${i}.sort.bam \
    > /home/u2015038/CGJ_analysis/CGJ_MAGs_sam/CGJ_MAGs_sam_rename111/bam/TPM/${i}.sort_TPM.tsv
done

echo "Pipeline completed!"
"""),
    # TPM计算/Samtools_caculation_of_TPM.R (line 1)
    "tpm-r": ("Original abundance table postprocessing", r"""library(tidyverse)
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM")
files <- list.files(getwd(), pattern = '_TPM.tsv', ignore.case = TRUE)
fileslist_input <- list()
for (file in files) {
  df <- read.csv(file, sep = '\t', check.names = F, row.names = 1, stringsAsFactors = F)
  fileslist_input[[sub("_TPM.tsv$", "", file)]] <- df
}
#
first_part_names <- sub("_.*", "", names(fileslist_input))
#
# df_test1 <- fileslist_input[["D2_MAGs.sort"]][row.names(fileslist_input[["D2_MAGs.sort"]]) != "*",]
# df_test1$Reads.Length <- df_test1$mapped_read / df_test1$length
# SUM_GMUhyj <- sum(df_test1$Reads.Length)
# df_test1$TPM <- (df_test1$Reads.Length / SUM_GMUhyj) * 1e6
# Define above code to function
compute_TPM <- function(df) {
  df_filtered <- df[row.names(df) != "*", ]
  df_filtered$Reads.Length <- df_filtered$mapped_read / df_filtered$length
  SUM_GMUhyj <- sum(df_filtered$Reads.Length)
  df_filtered$TPM <- (df_filtered$Reads.Length / SUM_GMUhyj) * 1e6
  return(df_filtered)
}
###
fileslist_input_with_TPM <- lapply(fileslist_input, compute_TPM)
###
# colnames(fileslist_input_with_TPM[["D3_MAGs.sort"]]) <- paste0(sub("_.*", "",names(fileslist_input_with_TPM["D3_MAGs.sort"])), sep = "_",
#                                                                    colnames(fileslist_input_with_TPM[["D3_MAGs.sort"]]))
fileslist_input_with_TPM_renamed <- lapply(names(fileslist_input_with_TPM), function(file_name) {
  df <- fileslist_input_with_TPM[[file_name]]
  colnames(df) <- paste0(sub("_.*", "", file_name), "_", colnames(df))
  return(df)
})
names(fileslist_input_with_TPM_renamed) <- names(fileslist_input_with_TPM)
### 如下，老老实实合并好了，不要用reduce之类的浪费时间2h就这么浪费了
# df1 <- fileslist_input_with_TPM_renamed[["D2_MAGs.sort"]] %>% rownames_to_column(., var = "Row.names")
# df2 <- fileslist_input_with_TPM_renamed[["D3_MAGs.sort"]] %>% rownames_to_column(., var = "Row.names")
# df3 <- fileslist_input_with_TPM_renamed[["D5-1_MAGs.sort"]] %>% rownames_to_column(., var = "Row.names")
# df4 <- fileslist_input_with_TPM_renamed[["D5-2_MAGs.sort"]] %>% rownames_to_column(., var = "Row.names")
# df_12 <- merge(df1, df2, by = "Row.names")
# df_123 <- merge(df_12, df3, by = "Row.names")
# df_1234 <- merge(df_123, df4, by = "Row.names")
df_keys <- names(fileslist_input_with_TPM_renamed)
merged_df <- NULL
for (key in df_keys) {
  temp_df <- fileslist_input_with_TPM_renamed[[key]] %>% rownames_to_column(var = "Row.names")
  if (is.null(merged_df)) {
    merged_df <- temp_df
  } else {
    merged_df <- merge(merged_df, temp_df, by = "Row.names")
  }
}
write.csv(merged_df,"CGJ_MAGs111_TMP.csv",row.names = F)
###
select_columns <- paste0(sub("_.*", "", names(fileslist_input_with_TPM_renamed)), "_TPM")
merged_dfSel <- merged_df[,c("Row.names",select_columns)] %>% column_to_rownames(., var = "Row.names")
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/eggnog_MAGsCombindUnmapped")
file_list <- list.files(pattern = 'emapper.annotations')
results <- list()
for (file in file_list) {
  df_ko <- read.csv(file,
                    sep = '\t', header = TRUE, skip = 4, check.names = FALSE,
                    na.strings = "-") %>%
    head(-3) %>%
    select(`#query`, KEGG_ko) %>%
    filter(!is.na(KEGG_ko)) %>%
    # Extract the part of the filename between 'CGJ_MAGs_' and '.emapper.annotations'
    mutate(filename = str_extract(basename(file),
                                  "(.*?)\\.annotations")) %>%
    mutate(filename = str_replace(filename, "\\.emapper", "")) %>%
    select(filename, everything())  # Move filename column to the first position
  results[[file]] <- df_ko
}
final_df <- bind_rows(results) %>%
  mutate(merge_ko = str_c(filename, `#query`, sep = "_"))
final_df -> eggnoe_KEGGAnnotation # 混合CGJ_MAGs_开头的和直接D2XXX开头的结果
# write.csv( eggnoe_KEGGAnnotation, ' eggnoe_KEGGAnnotation.csv')
###
# rownames(merged_dfSel) -> rownamestest
# new_files <- gsub("(_[0-9]+)_k141_", ".annotations_k141_", rownamestest)
# merged_dfSel$contigs <- row.names(merged_dfSel) %>%
#   gsub("(_[0-9]+)_k141_", ".annotations_k141_", .) %>%
#   gsub("CGJ_MAGs_", "", .)
# write.csv(merged_dfSel, "merged_dfSel.csv", row.names = T)
# df <- read.csv("merged_dfSel.csv", che)
merged_dfSel$contigs <- gsub("(_[0-9]+)_k141_", ".annotations_k141_", row.names(merged_dfSel))
merged_dfSel$contigs <- gsub("CGJ_MAGs_", "", merged_dfSel$contigs)
eggnoe_KEGGAnnotation -> eggnoe_KEGGAnnotation2
eggnoe_KEGGAnnotation2$merge_ko <- gsub("CGJ_MAGs_", "", eggnoe_KEGGAnnotation2$merge_ko)
MAGs111eggnoe_KEGG <- merge(eggnoe_KEGGAnnotation2, merged_dfSel,  by.x = "merge_ko",
                                  by.y = "contigs", all.x = T)
# setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM")
# write.csv(MAGs111eggnoe_KEGG, "MAGs111eggnoe_KEGGTMP.csv")
MAGs111eggnoe_KEGG2 <- MAGs111eggnoe_KEGG %>% na.omit()
MAGs111eggnoe_KEGG2$filename <- gsub('\\.annotations','', MAGs111eggnoe_KEGG2$filename)
MAGs111eggnoe_KEGG2$KEGG_ko <- gsub("ko:", "", MAGs111eggnoe_KEGG2$KEGG_ko)
write.csv(MAGs111eggnoe_KEGG2)
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM")

###
###
###
Samplemetadata <- read.csv('CGJ_DSS_Groups.csv', sep = ',', check.names = F)
Samplemetadata$Sample <- paste0(Samplemetadata$Sample, "_TPM")
### Sumarry MAGs TMP by sample groups
# Samplemetadata[Samplemetadata$Groups == 'DSS_F',]$Sample
MAGs111eggnoe_KEGG2$DSS_F_TPM <- rowSums(MAGs111eggnoe_KEGG2[,Samplemetadata[Samplemetadata$Groups == 'DSS_F',]$Sample])
MAGs111eggnoe_KEGG2$DSS_TPM <- rowSums(MAGs111eggnoe_KEGG2[,Samplemetadata[Samplemetadata$Groups == 'DSS',]$Sample])
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM")
write.csv(MAGs111eggnoe_KEGG2,'MAGs111eggnoe_KEGGTPM.csv', row.names = F)
MAGs111eggnoe_KEGG3 <- MAGs111eggnoe_KEGG2[, c('KEGG_ko','DSS_TPM')]
MAGs111eggnoe_KEGG4 <- MAGs111eggnoe_KEGG2[, c('KEGG_ko','DSS_F_TPM')]
# 后面发现humann3只能算一列所以要把两组数据分开导出
#
# Split the data frame into a list of data frames based on 'filename' grouping
sliced_data <- split(MAGs111eggnoe_KEGG3, MAGs111eggnoe_KEGG2$filename)
# Create the 'result' directory if it doesn't exist
if (!dir.exists("result_DSS")) {
  dir.create("result_DSS")
}

# Loop through the list of sliced data frames and save each as a separate file
for (filename in names(sliced_data)) {
  # Create a variable name from the filename (sanitized to avoid invalid variable names)
  sanitized_name <- as.character(filename)
  # Assign the sliced data frame to a new variable named after the 'filename'
  df_addfilenames <- sliced_data[[filename]]
  # Rename the columns except the first one by prefixing the filename
  colnames(df_addfilenames) <- c("KEGG_ko", paste0(sanitized_name, '_', colnames(df_addfilenames[,-1,drop =F])))
  # Define the file path to save the file
  file_path <- file.path("result_DSS", paste0(sanitized_name, "_DSS",".tsv"))
  # Save the modified sliced data as a CSV file in the 'result' directory
  write.table(df_addfilenames, file = file_path, row.names = FALSE, sep = '\t', quote = F)
}
# DSS-F
sliced_data <- split(MAGs111eggnoe_KEGG4, MAGs111eggnoe_KEGG2$filename)
if (!dir.exists("result_DSS_F")) {
  dir.create("result_DSS_F")
}

for (filename in names(sliced_data)) {
  sanitized_name <- as.character(filename)
  df_addfilenames <- sliced_data[[filename]]
  colnames(df_addfilenames) <- c("KEGG_ko", paste0(sanitized_name, '_', colnames(df_addfilenames[,-1,drop =F])))
  file_path <- file.path("result_DSS_F", paste0(sanitized_name, "_DSS_F",".tsv"))
  write.table(df_addfilenames, file = file_path, row.names = FALSE, sep = '\t', quote = F)
}
# test <- subset(MAGs111eggnoe_KEGG2, MAGs111eggnoe_KEGG2$filename %in% "D9_concoct_bin.126")
# Check the files saved in the 'result' directory
list.files("result")
# ####
# ####
# #### 后续用超算完成
# ####
# ####
# # conda activate biobakery4
# # humann -i /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs_pathway/humann_MAGs_reads_keggpathway_CGJ_MAGs_D2_concoct_bins.15_sub.tsv
# # -o /home/u2015038/TMP/humann_MAGs_reads_keggpathway_CGJ_MAGs_D2_concoct_bins.15_sublegacy --threads 6
# # --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc --input-format genetable
# # 后面发现humann3只能算一列所以要把两组数据分开导出
#
# #!/bin/bash
# #SBATCH --job-name=phylophlan
# #SBATCH --partition=cpu
# #SBATCH --nodes=1
# #SBATCH --ntasks-per-node=24
# #SBATCH --error=/home/u2015038/TMP/phylophlan_%J.err.log
# #SBATCH --output=/home/u2015038/TMP/phylophlan_%J.out.log
#
# source ~/.bashrc
# mamba activate biobakery4
# for i in `ls /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/result_DSS_F | awk -F '\.tsv' '{print $1}'`;
# do `humann -i /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/result_DSS_F/${i}.tsv
# -o /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/MAGS111_PathwayDSS_F/${i} --threads 6
# --pathways-database /home/u2015038/Data_base/humann3_db/humann-0.99/humann_legacy-0.99b/data/keggc --input-format genetable`;done

# for i in `ls /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/MAGS111_PathwayDSS`;
# do `cp /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/MAGS111_PathwayDSS/${i}/${i}_pathabundance.tsv
# /home/u2015038/CGJ_analysis/MAGs_humann_pathway/MAGs111_KEGG_summary/MAGS111_PathwayDSS/${i}_pathabundance.tsv`;done
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM/MAGS111_PathwayDSS")
pathwaylist.fileDSS <- list.files(pattern = '_pathabundance.tsv')
# dfDSS1 <- read.csv('CGJ_MAGs_D5-2_concoct_bins.61_DSS_pathabundance.tsv', check.names = F, row.names = 1, sep = '\t', header = T)
pathwayfileDSS_input <- list()
for (file in pathwaylist.fileDSS) {
  df <- read.csv(file, sep = '\t', check.names = F, row.names = 1, header = T)
  pathwayfileDSS_input[[file]] <- df
}
# combind MAGs pathway
# rownames(pathwayfileDSS_input$CGJ_MAGs_D2_concoct_bins.0_DSS_pathabundance.tsv)
# Initialize an empty list to store row names
all_rownames <- list()
# Loop through each data frame in the pathwayfileDSS_input list
for (file in names(pathwayfileDSS_input)) {
  # Extract row names from the current data frame
  rownames_df <- rownames(pathwayfileDSS_input[[file]])
  # Store the row names in the list with the file name as key (optional)
  all_rownames[[file]] <- rownames_df
}
# Combine all row names into a single data frame
combined_rownames <- do.call(rbind, lapply(all_rownames, function(x) data.frame(Row.names = x)))
# Optionally, you can assign a column to identify which data frame the rownames came from
combined_rownames$Source <- rep(names(all_rownames), sapply(all_rownames, length))
# View the final combined data frame with row names and source
head(combined_rownames)
combined_rownames -> pathwayfileDSScombined_rownames
# pathwayfileDSScombined_rownames -> duplicatedpathwayfileDSScombined_rownames
# duplicatedpathwayfileDSScombined_rownames <- duplicatedpathwayfileDSScombined_rownames[!duplicated(pathwayfileDSScombined_rownames$Row.names),]
duplicatedpathwayfileDSScombined_rownames <- pathwayfileDSScombined_rownames %>%
  distinct(Row.names, .keep_all = TRUE)
# pathwayway_merge <- merge(duplicatedpathwayfileDSScombined_rownames, pathwayfileDSS_input[["CGJ_MAGs_D2_concoct_bins.0_DSS_pathabundance.tsv"]],
#                           by.x = 'Row.names', by.y = 0, all.x = T)
MAGsDSSpathwayway_merge <- duplicatedpathwayfileDSScombined_rownames
for (file in names(pathwayfileDSS_input)) {
  dfpathwayfileDSS_input <- pathwayfileDSS_input[[file]]
  MAGsDSSpathwayway_merge <- merge(MAGsDSSpathwayway_merge, dfpathwayfileDSS_input,
                            by.x = 'Row.names', by.y = 0, all.x = T)
}
MAGsDSSpathwayway_merge[is.na(MAGsDSSpathwayway_merge)] <- 0
# 这种merge必须要指定第一个merge的模板，否则没法报错，就用上面duplicatedpathwayfileDSScombined_rownames 的方法就好了呀
# 后面发现用if else就可以破解，逻辑是if当前数据集是空的is.null就把第一个for loops写成一个新df，然后后面else就正常合并到已有的第一个df后面就好了
View(MAGsDSSpathwayway_merge)
MAGsDSSpathwayway_merge -> MAGsDSSpathwayway_mergefiltration
MAGsDSSpathwayway_mergefiltration <- subset(MAGsDSSpathwayway_mergefiltration,
                                            !Row.names %in% c("UNINTEGRATED", "UNMAPPED"))
write.csv(MAGsDSSpathwayway_mergefiltration, 'MAGsDSSpathwayway_mergefiltration.csv',row.names = F)
####
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM/MAGS111_PathwayDSS_F")
pathwaylist.fileDSS_F <- list.files(pattern = '_pathabundance.tsv')
pathwayfileDSS_F_input <- list()
for (file in pathwaylist.fileDSS_F) {
  df <- read.csv(file, sep = '\t', check.names = F, row.names = 1, header = T)
  pathwayfileDSS_F_input[[file]] <- df
}
rownames(pathwayfileDSS_F_input$CGJ_MAGs_D2_concoct_bins.0_DSS_F_pathabundance.tsv)
all_rownames <- list()
for (file in names(pathwayfileDSS_F_input)) {
  rownames_df <- rownames(pathwayfileDSS_F_input[[file]])
  all_rownames[[file]] <- rownames_df
}
combined_rownames <- do.call(rbind, lapply(all_rownames, function(x) data.frame(Row.names = x)))
combined_rownames$Source <- rep(names(all_rownames), sapply(all_rownames, length))
head(combined_rownames)
combined_rownames -> pathwayfileDSS_Fcombined_rownames
duplicatedpathwayfileDSS_Fcombined_rownames <- pathwayfileDSS_Fcombined_rownames %>%
  distinct(Row.names, .keep_all = TRUE)
MAGsDSS_Fpathwayway_merge <- duplicatedpathwayfileDSS_Fcombined_rownames
for (file in names(pathwayfileDSS_F_input)) {
  dfpathwayfileDSS_F_input <- pathwayfileDSS_F_input[[file]]
  MAGsDSS_Fpathwayway_merge <- merge(MAGsDSS_Fpathwayway_merge, dfpathwayfileDSS_F_input,
                                     by.x = 'Row.names', by.y = 0, all.x = T)
}
MAGsDSS_Fpathwayway_merge[is.na(MAGsDSS_Fpathwayway_merge)] <- 0
View(MAGsDSS_Fpathwayway_merge)
MAGsDSS_Fpathwayway_merge -> MAGsDSS_Fpathwayway_mergefiltration
MAGsDSS_Fpathwayway_mergefiltration <- subset(MAGsDSS_Fpathwayway_mergefiltration,
                                              !Row.names %in% c("UNINTEGRATED", "UNMAPPED"))
write.csv(MAGsDSS_Fpathwayway_mergefiltration, 'MAGsDSS_Fpathwayway_mergefiltration.csv',row.names = F)

#### Begin processing metagenome grouping data to MAGs111eggnoe_KEGG2 but drop MAGs extraction, summing over ko_num same to get data set
#### The pathway of humann3 MAGs is analyzed by MAGs contigs number, but merging by ko_num gives the overall result of sequence data.
MAGs111eggnoe_KEGG2 -> CGJhumannKEGG
CGJhumannKEGG_input <- column_to_rownames(CGJhumannKEGG, var = 'merge_ko') %>%
  select(-c("filename", "#query"))
CGJhumannKEGG_input_SumbyKONum <- CGJhumannKEGG_input %>%
  group_by(KEGG_ko) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>%
  select(-c("DSS_TPM", "DSS_F_TPM"))
################################################################################
# metagenome sequence all sample not mags but frome mags
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM")
# loop over Samplemetadata$Sample and slice CGJhumannKEGG_input_SumbyKONum by "KEGG_ko" and one sample column
# for i in Samplemetadata$Sample; do `sliced_dataCGJhumannKEGG_${i} <- CGJhumannKEGG_input_SumbyKONum[,c("KEGG_ko",${i})]`, done
for (i in Samplemetadata$Sample) {
  sliced_name <- paste0("CGJhumannKEGG_", i)
  sliced_df <- CGJhumannKEGG_input_SumbyKONum[, c("KEGG_ko", i)]
  # Assign it to a variable with the generated name
  assign(sliced_name, sliced_df)
  file_path <- file.path("MetagenomeAll", paste0(sliced_name,".tsv"))
  write.table(sliced_df , file = file_path, row.names = FALSE, sep = '\t', quote = F)
}
# 后面发现用if else就可以破解，逻辑是if当前数据集是空的is.null就把第一个for loops写成一个新df，然后后面else就正常合并到已有的第一个df后面就好了
CGJhumannKEGGcombind <- NULL
for (i in Samplemetadata$Sample) {
  sliced_df <- CGJhumannKEGG_input_SumbyKONum[, c("KEGG_ko", i)]
  if (is.null(CGJhumannKEGGcombind)) {
    CGJhumannKEGGcombind <- sliced_df
  } else {
    CGJhumannKEGGcombind <- merge(CGJhumannKEGGcombind, sliced_df, by = "KEGG_ko", all = TRUE)
  }
}
write.table(CGJhumannKEGGcombind, file = file.path("MetagenomeAll", paste0("CGJhumannKEGGcombind",".tsv")),
            row.names = FALSE, sep = '\t', quote = F)
#### 写文章的时候说用humann3注释好了，但是实际上我们用ggenes操作
#### 不行阿，格式不对
library(ggpicrust2)
library(readr)
library(tibble)
library(ggprism)
library(patchwork)
library(GGally)
library(MicrobiomeStat)
# p <- pathway_errorbar(abundance = kegg_abundance,
#                       daa_results_df = daa_annotated_results_df,
#                       Group = metadata$Environment,
#                       ko_to_kegg = TRUE,
#                       p_values_threshold = 0.05,
#                       order = "pathway_class",
#                       select = NULL,
#                       p_value_bar = TRUE,
#                       colors = NULL,
#                       x_lab = "pathway_name")
# 又要上超算搞东搞西了,超算注释出来的ko还没这个多

options(scipen= 999 )
# kegg_abundance <- ko2kegg_abundance(data = CGJhumannKEGGcombind)
# daa_results_df <- pathway_daa(kegg_abundance, metadata = Samplemetadata, group = "Groups", daa_method = "LinDA")
# daa_results_df_sub <- subset(daa_results_df, feature == 'ko00380')
# daa_annotated_results_df <- pathway_annotation(pathway = "KO", daa_results_df = daa_results_df, ko_to_kegg = TRUE)
#
#
# write.csv(kegg_abundance, 'kegg_abundance.csv', row.names = T)
#
#
# CGJhumannKEGGcombind_sub <- subset(CGJhumannKEGGcombind, KEGG_ko %in% 'K04113,K20903')
#############################################################################################################################################
###############################################
############################################### 超算结果有ko00380
###############################################
#############################################################################################################################################
# 以下结果来自humann3 pathway的结果而不是ggpicrust2的结果，都是用K01442之类的数据作为Input
# 以下结果来自humann3 pathway的结果而不是ggpicrust2的结果，都是用K01442之类的数据作为Input
# 以下结果来自humann3 pathway的结果而不是ggpicrust2的结果，都是用K01442之类的数据作为Input
# 以下结果来自humann3 pathway的结果而不是ggpicrust2的结果，都是用K01442之类的数据作为Input
setwd("C:/Users/Rainjie/Desktop/CGJ_MAGsCombindUnmapped_FldB_FldC_prot_result/MAGs111_TMP/TPM/MetagenomeAll/Summary_humann3")
pathwaylistSumarryHumannfilepath <- list.files(pattern = '_pathabundance.tsv')
pathwaylistSumarryHumann3 <- list()
for (file in pathwaylistSumarryHumannfilepath) {
  df <- read.csv(file, sep = '\t', check.names = F, row.names = 1, header = T)
  pathwaylistSumarryHumann3[[file]] <- df
}
# rownames(pathwaylistSumarryHumann3$CGJ_MAGs_D2_concoct_bins.0_DSS_F_pathabundance.tsv)
# Initialize the combined data frame
# Loop over each sample-specific column
# Initialize the merged data frame
CGJhumannSummaryKEGGcombind <- NULL
for (i in Samplemetadata$Sample) {
  file_name <- paste0("CGJhumannKEGG_", i, "_pathabundance.tsv")
  sliced_df <- pathwaylistSumarryHumann3[[file_name]]
  sliced_df <- tibble::rownames_to_column(sliced_df, var = "KEGG_ko")
  if (is.null(CGJhumannSummaryKEGGcombind)) {
    CGJhumannSummaryKEGGcombind <- sliced_df
  } else {
    CGJhumannSummaryKEGGcombind <- merge(
      CGJhumannSummaryKEGGcombind,
      sliced_df, by = "KEGG_ko", all = TRUE
    )
  }
}
CGJhumannSummaryKEGGcombind[is.na(CGJhumannSummaryKEGGcombind)] <- 0
CGJhumannSummaryKEGGcombind <- column_to_rownames(CGJhumannSummaryKEGGcombind, var = 'KEGG_ko')
base::subset(CGJhumannSummaryKEGGcombind, row.names(CGJhumannSummaryKEGGcombind) == 'ko00380')
# 借助ggpicrust2完成差异分析
Samplemetadata -> Samplemetadata2
Samplemetadata2$Sample <- paste0("CGJhumannKEGG_", Samplemetadata2$Sample, "_Abundance")
# kegg_abundance <- ko2kegg_abundance(data = CGJhumannKEGGcombind) #
daa_results_df <- pathway_daa(CGJhumannSummaryKEGGcombind, metadata = Samplemetadata2, group = "Groups", daa_method = "DESeq2", p.adjust = "BH")
subset(daa_results_df, feature %in% 'ko00380')
# daa_results_df_sub <- subset(daa_results_df, feature == 'ko00380')
daa_annotated_results_df2 <- pathway_annotation(pathway = "KO", daa_results_df = daa_results_df, ko_to_kegg = FALSE)
# 以下结果来自ggpicrust2的结果，都是用K01442之类的数据作为Input
# 以下结果来自ggpicrust2的结果，都是用K01442之类的数据作为Input
# 以下结果来自ggpicrust2的结果，都是用K01442之类的数据作为Input
CGJggpicrust2SummaryKEGGcombind <- ko2kegg_abundance(data = CGJhumannKEGGcombind)
base::subset(CGJggpicrust2SummaryKEGGcombind, row.names(CGJggpicrust2SummaryKEGGcombind) %in% 'ko00380')
# save(list = ls(), file = 'CGJ_TMP-20250804.Rdata')
# 不太好改不搞了
keggpathwaykoannotationColumnNames <- c("pathway_name", "pathway_description", "pathway_class", "pathway_map")
keggpathwaykoannotation <- read.csv("kegg_pathway_map_koannotation.csv",  header = F, check.names = F,
                                    sep = ',', col.names = keggpathwaykoannotationColumnNames)
row.names(keggpathwaykoannotation) <- keggpathwaykoannotation$pathway_name
# keggpathwaykoannotation$pathway_nam <- row.names(keggpathwaykoannotation)
# 把上面那种注释不完整的结果洗掉
daa_annotated_results_df <- base::merge(daa_results_df, keggpathwaykoannotation, by.x = 'feature', by.y = 0,
                                        all.x = T)
# daa_annotated_results_df$pathway_nam <- daa_annotated_results_df$feature
CGJhumannSummaryKEGGcombindFilter <- CGJhumannSummaryKEGGcombind %>%
  filter(!row.names(CGJhumannSummaryKEGGcombind) %in% c("UNINTEGRATED", "UNMAPPED"))
daa_annotated_results_dfFilter <- daa_annotated_results_df %>%
  filter(!feature %in% c("UNINTEGRATED", "UNMAPPED")) %>% na.omit()
CGJhumannSummaryKEGGcombindFilter2 <- subset(CGJhumannSummaryKEGGcombindFilter,
                                             row.names(CGJhumannSummaryKEGGcombindFilter) %in% daa_annotated_results_dfFilter$feature)
write.csv(CGJhumannSummaryKEGGcombindFilter2, "CGJhumannSummaryKEGGcombindFilter.csv", row.names = T)
write.csv(daa_annotated_results_dfFilter,"CGJhumannSummaryKEGGcombindFilter_daa.csv", row.names = F)
View(subset(CGJhumannSummaryKEGGcombindFilter2, row.names(CGJhumannSummaryKEGGcombindFilter2) %in% "ko00380"))
# REACTION: R12493 in KEGG
View(subset(daa_annotated_results_dfFilter, feature %in% c("ko00380", "ko00920", "ko00130")))
View(subset(CGJhumannKEGGcombind, KEGG_ko %in% c('K01039', 'K01040','K08298', 'K13607', 'K28070','K24016','K13607')))
p <- pathway_errorbar(abundance = CGJhumannSummaryKEGGcombindFilter2,
                      daa_results_df = daa_annotated_results_dfFilter,
                      Group = Samplemetadata2$Groups,
                      ko_to_kegg = TRUE,
                      p_values_threshold = 0.05,
                      select = NULL,order = "group",
                      p_value_bar = F,
                      colors = NULL,
                      x_lab = "pathway_description")
pdf('CGJhumannSummaryKEGGcombind.pdf', width = 17, height = 7)
print(p)
dev.off()
# 这个ggpicrust2的结果竟然是用Relative abundance表示的，也就是说适用于16S功能预测那种，也就是说我不能接受
# 所以直接修改源码，#87
# relative_abundance_mat <- apply(t(errorbar_abundance_mat), 1, function(x)
# x / sum(x))
# 修改为 relative_abundance_mat <- errorbar_abundance_mat
# trace(ggpicrust2::pathway_errorbar, edit = T)
# 一次性的，下次又要改
#############################################################################################################################################
###############################################
############################################### 用热图表示ko00380的TMP丰度，整个测序而不是MAGs，MAGs留给下一个部分专门的MAGs部分
###############################################
#############################################################################################################################################
CGJhumannKEGG_input_SumbyKONum -> KONUM_input
KONUM_input <- column_to_rownames(KONUM_input, var = 'KEGG_ko')
daa_results_KONUM <- pathway_daa(KONUM_input, metadata = Samplemetadata, group = "Groups", daa_method = "DESeq2", p.adjust = "BH")
# 结果太差了用这个p_values
daa_results_KONUMdda <- subset(daa_results_KONUM, p_values <= 0.05)
KONUM_input_heatmap <- subset(KONUM_input, row.names(KONUM_input) %in% daa_results_KONUMdda$feature)
KONUM_input_heatmapMerge <- base::merge(KONUM_input_heatmap, daa_results_KONUMdda,
                                         by.x = 0, by.y = 'feature', all.x = TRUE)
write.csv(KONUM_input_heatmapMerge, 'KONUM_input_heatmap.csv', row.names = F)
# pathway_heatmap(abundance = KONUM_input_heatmap, metadata = Samplemetadata, group = "Groups") -> KONUM_input_heatmap_fig
kegg_pathway_htext <- read.csv('kegg pathway htext.txt', sep = '\t')
KONUM_input_heatmapAnnot <- dplyr::left_join(KONUM_input_heatmapMerge, kegg_pathway_htext, join_by('Row.names' =='KO'))
write.csv(KONUM_input_heatmapAnnot, 'KONUM_input_heatmap.csv', row.names = F)

####ko编号找不出个结果，使用huamnn3直接出来的CGJ_humann3_genefamilies.tsv比对好了
#### 争取能找到uniport编号和KO编号的对应
CGJ_humann3_genefamilies <- read.csv('CGJ_humann3_genefamilies.tsv', sep = '\t',check.names = F)
CGJ_MAGsCombindUnmapped_ILA_LAA_result <- read.csv("CGJ_MAGsCombindUnmapped_ILA_LAA_result.csv", sep = ',')
# What does A0A0M1ISZ3_9CLOT mean?
#   A0A0M1ISZ3 → This is the UniProt accession number (a unique identifier for the protein sequence).
# _9CLOT → This is a taxonomy code used by UniProt to denote the organism the protein is from.
# CGJ_MAGsCombindUnmapped_ILA_LAA_resultSepID <- separate(CGJ_MAGsCombindUnmapped_ILA_LAA_result, Seq_ID, into = c("Seq", 'geneclustNum'),
#                                                         sep = '_(?=[^_]+$',remove = FALSE)
# extract() is a hidden gem in tidyr for exactly these tricky cases when separate() just won’t cut it due to regex limitations.
# Extract a character column into multiple columns using regular expression groups
CGJ_MAGsCombindUnmapped_ILA_LAA_resultSepID <- tidyr::extract(
  CGJ_MAGsCombindUnmapped_ILA_LAA_result,
  col = Seq_ID,
  into = c("Seq", "geneclustNum"),
  regex = "^(.*)_(\\d+)$"
)
# 注意你还是用sample sequence分析别整活了，所以不要用CGJ_MAGsCombindUnmapped_ILA_LAA去对比
# #
# # View(CGJ_humann3_genefamilies)
# # head(CGJ_humann3_genefamilies$`# Gene Family`, 10)
# # GeneFamilyID <- as.data.frame(CGJ_humann3_genefamilies$`# Gene Family`)
# # GeneFamilyIDcleanedf2 <- GeneFamilyIDcleanedf %>%
# #   mutate(base_id2 = sub(":.*", "", GeneFamilyIDcleanedf$base_id)) %>%  # remove everything after "|"
# #   distinct(base_id2, .keep_all = TRUE)
# CGJ_humann3_genefamiliesuniref90 <- CGJ_humann3_genefamilies %>%
#   dplyr::filter(grepl("UniRef90", `# Gene Family`))
# GeneFamilyIDcleanedf <- CGJ_humann3_genefamiliesuniref90 %>%
#   mutate(base_id = sub("\\|.*", "", CGJ_humann3_genefamiliesuniref90$`# Gene Family`)) %>%  # remove everything after "|"
#   distinct(base_id, .keep_all = TRUE)
# GeneFamilyIDcleanedfS <- tidyr::separate(GeneFamilyIDcleanedf, base_id, into = c('database', 'uniref'), remove = FALSE,
#                                          extra = "merge", fill = 'right')
# #
# uniref_vector <- GeneFamilyIDcleanedfS$uniref
# n <- length(uniref_vector)
# chunk_size <- 9000
# # Loop over each chunk and write to CSV
# for (i in seq(1, n, by = chunk_size)) {
#   chunk <- uniref_vector[i:min(i + chunk_size - 1, n)]
#   chunk_df <- data.frame(uniref = chunk)
#
#   # Define file name (e.g., uniref_chunk_1.csv, uniref_chunk_2.csv, ...)
#   file_index <- ceiling(i / chunk_size)
#   file_name <- paste0("uniref_chunk_", file_index, ".csv")
#
#   # Write to CSV
#   write.csv(chunk_df, file = file_name, row.names = FALSE)
# }
CGJ_humann3_genefamiliesCOG <- read.csv('CGJ_humann3_genefamilies.tsv', sep = '\t',check.names = F)
"""),
    # samtools_TPM步骤.txt (line 1)
    "mapping": ("Alignment command notes", r"""(完整路径)/bwa-mem2 index contigs.fa
(完整路径)/bwa-mem2 mem -t 180 contigs.fa 1.fq.gz 2.fq.gz > aligen.sam
samtools view -Sb -@180 aligen.sam > aligen.bam
samtools sort -@180 aligen.bam -o aligen_sort.bam
samtools index -@ 180 aligen_sort.bam
samtools idxstats -@ 180 aligen_sort.bam > aligen_result.txt
sed -i "1 i GeneID\t\length\tmapped_read\tunmapped_read" aligen_result.txt
"""),
    # TPM计算/samtools_TPM.txt (line 1)
    "idxstats": ("Read count command notes", r"""(完整路径)/bwa-mem2 index contigs.fa
(完整路径)/bwa-mem2 mem -t 180 contigs.fa 1.fq.gz 2.fq.gz > aligen.sam
samtools view -Sb -@180 aligen.sam > aligen.bam
samtools sort -@180 aligen.bam -o aligen_sort.bam
samtools index -@ 180 aligen_sort.bam
samtools idxstats -@ 180 aligen_sort.bam > aligen_result.txt
sed -i "1 i GeneID\t\length\tmapped_read\tunmapped_read" aligen_result.txt
"""),
    # Binning_UnmappedReads/只有成对的reads才能megahit组装.txt (line 1)
    "pair-notes": ("Notes on paired unmapped reads", r"""
"""),
    # Binning_UnmappedReads/bowtie2_samtools.job (line 1)
    "bowtie2_samtools": ("Unmapped reads: bowtie2 samtools", r"""(bowtie2 -p 16 --un-conc-gz all_unmapped_R%.fq.gz -k 20 -x /home/u2015038/CGJ_analysis/bowtie2_index/CGJ_contigs_index/CGJ_MAGs_D2.contigs/CGJ_MAGs_D2.contigs -q -1 /home/u2015038/LT-20240801-1-10/raw_data/D2_1.fq.gz -2 /home/u2015038/LT-20240801-1-10/raw_data/D2_2.fq.gz | samtools view -@16 -Sb -o test.D2.bam) 3>&1 1>&2 2>&3
# 后续你要提取paried unmapped进行megahit，所以要用的参数： -f 13
"""),
    # Binning_UnmappedReads/CGJ_Bowtie2_unmapped.job (line 1)
    "bowtie2_unmapped": ("Unmapped reads: Bowtie2 unmapped", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble
# 直接用该测序reads组装的contigs作为index把没有mapped上去的reads写进bam文件，那么用蛋白建立index可以么？

conda activate biobakery4
for i in $(ls /home/u2015038/LT-20240801-1-10/raw_data | awk -F '_' '{print $1}' | uniq)
do
  (bowtie2 -p 16 --un-conc-gz /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads/${i}__unmapped_R%.fq.gz -k 20 -x /home/u2015038/CGJ_analysis/bowtie2_index/CGJ_contigs_index/CGJ_MAGs_${i}.contigs/CGJ_MAGs_${i}.contigs -q -1 /home/u2015038/LT-20240801-1-10/raw_data/${i}_1.fq.gz -2 /home/u2015038/LT-20240801-1-10/raw_data/${i}_2.fq.gz | samtools view -@16 -Sb -o /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads/${i}.bam) 3>&1 1>&2 2>&3
done
"""),
    # Binning_UnmappedReads/CGJ_paired_unmapped_binning.job (line 1)
    "paired_unmapped_binning": ("Unmapped reads: paired unmapped binning", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble
# 有个bug，必须在metawrap-env才能提交任务不然报错
mamba activate metawrap-env

for i in $(ls /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads | grep 'paired_unmapped' | awk -F '_paired_unmapped' '{print $1}')
do
  metawrap binning -a /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/GCJ_paired_unmapped_mix/Paried_unmapped_final.contigs.fa -o /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads_binning/${i}_Unmapped_reads_binning -t 20 -l 1000--metabat2 --maxbin2 --concoct /home/u2015038/LT-20240801-1-10/raw_data/${i}_1.fastq /home/u2015038/LT-20240801-1-10/raw_data/${i}_2.fastq
done
"""),
    # Binning_UnmappedReads/CGJ_paired_unmapped_binning2.job (line 1)
    "paired_unmapped_binning2": ("Unmapped reads: paired unmapped binning2", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble
# 有个bug，必须在metawrap-env才能提交任务不然报错
mamba activate metawrap-env

for i in $(ls /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads | grep 'paired_unmapped' | awk -F '_paired_unmapped' '{print $1}')
do
  metawrap binning -a /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/GCJ_paired_unmapped_mix/Paried_unmapped_final.contigs.fa -o /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads_binning2/${i}_Unmapped_reads_binning -t 24 --metabat2 --maxbin2 --concoct /home/u2015038/LT-20240801-1-10/raw_data/${i}_1.fastq /home/u2015038/LT-20240801-1-10/raw_data/${i}_2.fastq
done
"""),
    # Binning_UnmappedReads/CGJ_samtofastq_paired_unmapped.job (line 1)
    "samtofastq_paired_unmapped": ("Unmapped reads: samtofastq paired unmapped", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=12
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble


conda activate biobakery4
for i in $(ls /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads | grep '.bam' | awk -F '\\.bam' '{print $1}')
do
  samtools fastq -@ 8 /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads/${i}_paired_unmapped.bam -1 /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_paired_reads/${i}_paired_unmapped_R1.fastq.gz -2 /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_paired_reads/${i}_paired_unmapped_R2.fastq.gz -n
done
"""),
    # Binning_UnmappedReads/CGJ_samtools_paired_unmapped.job (line 1)
    "samtools_paired_unmapped": ("Unmapped reads: samtools paired unmapped", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=12
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble


conda activate biobakery4
for i in $(ls /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads | grep '.bam' | awk -F '\\.bam' '{print $1}')
do
  samtools view -b -f 13 /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads/${i}.bam > /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_reads/${i}_paired_unmapped.bam
done
"""),
    # Binning_UnmappedReads/CGJ_samtools_paired_unmapped_mix_assemble_megahit.job (line 1)
    "samtools_paired_unmapped_mix_assemble_megahit": ("Unmapped reads: samtools paired unmapped mix assemble megahit", r"""#!/bin/bash
#SBATCH --job-name=MAG_CGJ
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=12
#SBATCH --error=/home/u2015038/TMP/CGJ_unmapped_%J.err.log
#SBATCH --output=/home/u2015038/TMP/CGJ_unmapped_%J.out.log


#Command: /Users/nicoleschrad/opt/anaconda3/bin/megahit_core assemble -s /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/tmp/k27/27 -o /Users/nicoleschrad/Mirror/USDA/Sequencing/novogene/usftp21.novogene.com/01.RawData/A/megahit_out/intermediate_contigs/k27 -t 16 --min_standalone 300 --prune_level 2 --merge_len 20 --merge_similar 0.95 --cleaning_rounds 5 --disconnect_ratio 0.1 --low_local_ratio 0.2 --cleaning_rounds 5 --min_depth 2 --bubble_level 2 --max_tip_len -1 --careful_bubble

conda activate megahit
cd /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/Unmapped_paired_reads
megahit -1 D2_paired_unmapped_R1.fastq.gz,D3_paired_unmapped_R1.fastq.gz,D5-1_paired_unmapped_R1.fastq.gz,D5-2_paired_unmapped_R1.fastq.gz,D5-4_paired_unmapped_R1.fastq.gz,D5-7_paired_unmapped_R1.fastq.gz,D5-9_paired_unmapped_R1.fastq.gz,D5_paired_unmapped_R1.fastq.gz,D8_paired_unmapped_R1.fastq.gz,D9_paired_unmapped_R1.fastq.gz -2 D2_paired_unmapped_R2.fastq.gz,D3_paired_unmapped_R2.fastq.gz,D5-1_paired_unmapped_R2.fastq.gz,D5-2_paired_unmapped_R2.fastq.gz,D5-4_paired_unmapped_R2.fastq.gz,D5-7_paired_unmapped_R2.fastq.gz,D5-9_paired_unmapped_R2.fastq.gz,D5_paired_unmapped_R2.fastq.gz,D8_paired_unmapped_R2.fastq.gz,D9_paired_unmapped_R2.fastq.gz -o /home/u2015038/LT-20240801-1-10/CGJ_Bowtie2_unmapped/GCJ_paired_unmapped_mix -t 12 -m 0.8 --min-contig-len 1000
"""),
}


if __name__ == "__main__":
    sys.exit(main())
