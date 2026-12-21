#!/usr/bin/env python3
"""
Curates MERS-CoV metadata in an NDJSON stream from stdin and writes to stdout:
  1. Standardizes `host` from GenBank's `host_species` into clean epidemiological
     categories (Human, Camel, Bat, Llama, Sheep, Goat, Donkey, Bovidae).
  2. Cleans stray whitespace in `strain` names.
"""

import argparse
import json
import re
from sys import stdin, stdout


EXACT_HOST_MAP = {
    "homo sapiens": "Human",
    "human": "Human",
    "camelus dromedarius": "Camel",
    "camelus bactrianus": "Camel",
    "camelus": "Camel",
    "camelus sp.": "Camel",
    "dromedary": "Camel",
    "camel": "Camel",
    "lama glama": "Llama",
    "vicugna pacos": "Alpaca",
    "ovis aries": "Sheep",
    "capra hircus": "Goat",
    "equus asinus": "Donkey",
    "bovidae": "Bovidae",
    "bos taurus": "Cattle",
    "chiroptera": "Bat",
}

BAT_GENERA = (
    "vespertilio",
    "pipistrellus",
    "hypsugo",
    "neoromicia",
    "laephotis",
    "rhinolophus",
    "taphozous",
    "ia ",
    "nycteris",
    "eptesicus",
    "myotis",
    "miniopterus",
    "scotophilus",
    "rousettus",
    "hipposideros",
    "tyloncteris",
    "tylonycteris",
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Standardize MERS-CoV host categories and clean strain names in NDJSON records."
    )
    parser.add_argument(
        "--host-species-field",
        default="host_species",
        help="Input field containing the raw GenBank host-name.",
    )
    parser.add_argument(
        "--host-field",
        default="host",
        help="Output field for the standardized host category.",
    )
    parser.add_argument(
        "--strain-field",
        default="strain",
        help="Field containing the strain name.",
    )
    return parser.parse_args()


def standardize_host(raw_host: str) -> str:
    if not raw_host:
        return ""
    norm = re.sub(r"\s+", " ", raw_host.strip()).lower()
    if norm in EXACT_HOST_MAP:
        return EXACT_HOST_MAP[norm]
    if "camel" in norm or "dromedary" in norm:
        return "Camel"
    if "human" in norm or "homo sapiens" in norm:
        return "Human"
    if any(norm.startswith(g) for g in BAT_GENERA) or "bat" in norm or "chiroptera" in norm:
        return "Bat"
    # Fall back to raw host string (capitalized) for unexpected future hosts
    return raw_host.strip()


def clean_strain(strain: str) -> str:
    if not strain:
        return ""
    # Collapse internal whitespace and trim surrounding whitespace/slashes
    cleaned = re.sub(r"\s+", " ", strain.strip())
    return cleaned


def main():
    args = parse_args()

    for line in stdin:
        record = json.loads(line)
        raw_host = record.get(args.host_species_field, "") or ""
        record[args.host_field] = standardize_host(raw_host)
        # Preserve GenBank sampling country before annotations.tsv overrides
        # region/country/division/location with location of acquisition for travel cases.
        record["sampling_country"] = record.get("country", "") or ""
        if args.strain_field in record and record[args.strain_field]:
            record[args.strain_field] = clean_strain(record[args.strain_field])
        stdout.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
