"""Audit the public Kinome annotations response without retaining prediction values."""

import argparse
import hashlib
import json
import re
from urllib.request import urlopen


def audit(accession):
    if not re.fullmatch(r"[A-Z0-9]{6,10}", accession):
        raise ValueError("Expected a UniProt accession")
    url = "https://alphafold.ebi.ac.uk/api/kinase-annotations/" + accession
    with urlopen(url, timeout=45) as response:
        raw = response.read()
    payload = json.loads(raw)
    rows = payload["results"]
    if not isinstance(rows, list):
        raise TypeError("Unsupported results schema")
    paths = set()

    def inspect(value, path):
        if isinstance(value, dict):
            for key, child in value.items():
                paths.add(path + "." + key)
                inspect(child, path + "." + key)
        elif isinstance(value, list):
            for child in value:
                inspect(child, path + "[]")

    inspect(rows, "results")
    return {
        "source": url,
        "license": payload["license"]["url"],
        "rows": len(rows),
        "response_sha256": hashlib.sha256(raw).hexdigest(),
        "fields": sorted(paths),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accessions", nargs="+")
    print(json.dumps([audit(a) for a in parser.parse_args().accessions], indent=2))
