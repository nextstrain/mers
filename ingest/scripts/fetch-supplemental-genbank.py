#!/usr/bin/env python3
"""
Fetch supplemental GenBank records (e.g. published sequences still marked
suppressed in NCBI search and therefore omitted by `datasets download virus
genome taxon`) and append them to an NCBI Datasets NDJSON stream if not already
present.

Fetches from NCBI Entrez EFetch (`rettype=gbwithparts`), with automatic fallback
to ENA (`ebi.ac.uk/ena/browser/api/embl/<acc>`), and formats every record with
the exact field schema produced by `format_ncbi_datasets_ndjson`.
"""

import argparse
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime

from Bio import SeqIO


def parse_genbank_date(raw: str) -> str:
    """Convert GenBank dates like '15-Dec-2025', 'Dec-2025', '2025' to ISO YYYY-MM-DD."""
    if not raw:
        return ""
    raw = raw.strip()
    for fmt, out_fmt in (
        ("%d-%b-%Y", "%Y-%m-%d"),
        ("%b-%Y", "%Y-%m"),
        ("%Y-%m-%d", "%Y-%m-%d"),
        ("%Y-%m", "%Y-%m"),
        ("%Y", "%Y"),
    ):
        try:
            return datetime.strptime(raw, fmt).strftime(out_fmt)
        except ValueError:
            continue
    return raw


def parse_iso_timestamp(raw: str) -> str:
    d = parse_genbank_date(raw)
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", d):
        return f"{d}T00:00:00Z"
    return d


def fetch_record(accession: str, retries: int = 3):
    """Fetch a SeqRecord from NCBI EFetch (GenBank) with fallback to ENA (EMBL)."""
    acc_base = accession.split(".")[0]
    sources = [
        (
            "genbank",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            + urllib.parse.urlencode(
                {"db": "nuccore", "id": accession, "rettype": "gbwithparts", "retmode": "text"}
            ),
        ),
        ("embl", f"https://www.ebi.ac.uk/ena/browser/api/embl/{acc_base}"),
    ]

    last_err = None
    for fmt, url in sources:
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "nextstrain-mers-ingest"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    text = resp.read().decode("utf-8", errors="replace")
                record = SeqIO.read(io.StringIO(text), fmt)
                return record
            except Exception as err:
                last_err = err
                if attempt + 1 < retries:
                    time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch supplemental accession {accession}: {last_err}")


def record_to_ndjson(record) -> dict:
    source_feat = next((f for f in record.features if f.type == "source"), None)
    qual = source_feat.qualifiers if source_feat else {}

    def qfirst(key: str) -> str:
        vals = qual.get(key, [])
        return str(vals[0]).strip() if vals else ""

    acc_version = record.id.strip()
    acc_base = acc_version.split(".")[0]

    # Parse taxid from /db_xref="taxon:1335626"
    tax_id = ""
    for xref in qual.get("db_xref", []):
        if str(xref).startswith("taxon:"):
            tax_id = str(xref).split(":", 1)[1].strip()
            break

    # Extract submitter authors/affiliation from Direct Submission reference
    submitter_names = ""
    submitter_affiliation = ""
    submitter_country = ""
    refs = record.annotations.get("references", [])
    if refs:
        ref = refs[-1]
        if getattr(ref, "authors", ""):
            # Convert "Sabyrzhan,T., Nuralibekov,S. and Khan,Y." -> "Sabyrzhan,T.,Nuralibekov,S.,Khan,Y."
            authors_raw = re.sub(r"\s+and\s+", ", ", ref.authors.strip())
            submitter_names = re.sub(r",\s+", ",", authors_raw)
        journal = getattr(ref, "journal", "") or ""
        m = re.match(r"Submitted\s*\([^)]*\)\s*(.*)", journal.strip(), flags=re.S)
        if m:
            aff = re.sub(r"\s+", " ", m.group(1)).strip()
            submitter_affiliation = aff
            if "," in aff:
                submitter_country = aff.rsplit(",", 1)[-1].strip().rstrip(".")

    geo_loc = qfirst("geo_loc_name") or qfirst("country")
    collection_date = parse_genbank_date(qfirst("collection_date"))
    locus_date = parse_iso_timestamp(str(record.annotations.get("date", "")))
    desc = (record.description or "").lower()
    completeness = "COMPLETE" if "complete genome" in desc else "PARTIAL"
    isolate = qfirst("isolate") or qfirst("strain") or acc_base
    seq_str = str(record.seq).upper()

    return {
        "accession": acc_base,
        "accession_version": acc_version,
        "sourcedb": "GenBank",
        "sra-accs": "",
        "isolate-lineage": isolate,
        "geo-region": "",
        "geo-location": geo_loc,
        "isolate-collection-date": collection_date,
        "release-date": locus_date,
        "update-date": locus_date,
        "length": str(len(seq_str)),
        "host-name": qfirst("host"),
        "isolate-lineage-source": qfirst("isolation_source"),
        "biosample-acc": "",
        "submitter-names": submitter_names,
        "submitter-affiliation": submitter_affiliation,
        "submitter-country": submitter_country,
        "completeness": completeness,
        "virus-name": qfirst("organism") or str(record.annotations.get("organism", "")),
        "virus-tax-id": tax_id,
        "sequence": seq_str,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary-ndjson", required=True, help="Primary NCBI Datasets NDJSON")
    parser.add_argument(
        "--accessions",
        nargs="*",
        default=[],
        help="Supplemental GenBank accessions to fetch if missing from primary NDJSON",
    )
    parser.add_argument("--output-ndjson", required=True, help="Combined output NDJSON")
    args = parser.parse_args()

    existing_accessions: set[str] = set()
    with open(args.primary_ndjson) as fin, open(args.output_ndjson, "w") as fout:
        for line in fin:
            if not line.strip():
                continue
            rec = json.loads(line)
            acc = str(rec.get("accession", "")).strip()
            if acc:
                existing_accessions.add(acc)
            fout.write(line)

        added = 0
        for acc in args.accessions:
            acc = acc.strip()
            if not acc:
                continue
            acc_base = acc.split(".")[0]
            if acc_base in existing_accessions:
                print(
                    f"Supplemental accession {acc} already present in primary NCBI download; skipping.",
                    file=sys.stderr,
                )
                continue
            print(f"Fetching supplemental GenBank record {acc}...", file=sys.stderr)
            seq_record = fetch_record(acc)
            ndjson_rec = record_to_ndjson(seq_record)
            fout.write(json.dumps(ndjson_rec) + "\n")
            existing_accessions.add(ndjson_rec["accession"])
            added += 1
            print(
                f"  Added {ndjson_rec['accession_version']} ({ndjson_rec['length']} bp, "
                f"{ndjson_rec['isolate-lineage']}, {ndjson_rec['geo-location']}, "
                f"{ndjson_rec['isolate-collection-date']}, {ndjson_rec['host-name']})",
                file=sys.stderr,
            )

    print(f"Supplemental fetch complete: added {added} record(s).", file=sys.stderr)


if __name__ == "__main__":
    main()
