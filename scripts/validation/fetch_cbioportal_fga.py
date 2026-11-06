"""Fetch FRACTION_GENOME_ALTERED for the TCGA PanCanAtlas 2018 cBioPortal studies.

Writes cbioportal_fga.tsv and cbioportal_fga.meta.json under ONCA_DATA_DIR/validation.
Public open API, no credentials. Output is data only and is never committed.
"""

from __future__ import annotations

import fnmatch
import hashlib
import json
from datetime import date

import httpx

from onca.config import data_dir

API = "https://www.cbioportal.org/api"
STUDY_PATTERN = "*_tcga_pan_can_atlas_2018"
ATTRIBUTE = "FRACTION_GENOME_ALTERED"


def main() -> None:
    out_dir = data_dir() / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows: list[tuple[str, str, float]] = []
    with httpx.Client(base_url=API, headers={"User-Agent": "onca-validation"}, timeout=120) as c:
        r = c.get("/studies", params={"projection": "SUMMARY"})
        r.raise_for_status()
        studies = sorted(
            s["studyId"] for s in r.json() if fnmatch.fnmatch(s["studyId"], STUDY_PATTERN)
        )
        for sid in studies:
            r = c.get(
                f"/studies/{sid}/clinical-data",
                params={
                    "clinicalDataType": "SAMPLE",
                    "attributeId": ATTRIBUTE,
                    "projection": "SUMMARY",
                },
            )
            r.raise_for_status()
            for d in r.json():
                try:
                    rows.append((d["sampleId"], sid, float(d["value"])))
                except ValueError:
                    continue
    rows.sort()
    tsv = out_dir / "cbioportal_fga.tsv"
    lines = ["sample_id\tstudy_id\tfraction_genome_altered"]
    lines += [f"{a}\t{b}\t{v!r}" for a, b, v in rows]
    tsv.write_text("\n".join(lines) + "\n")
    meta = {
        "fetched": date.today().isoformat(),
        "api": API,
        "studies": studies,
        "rows": len(rows),
        "sha256": hashlib.sha256(tsv.read_bytes()).hexdigest(),
    }
    (out_dir / "cbioportal_fga.meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"{len(rows)} rows from {len(studies)} studies -> {tsv}")


if __name__ == "__main__":
    main()
