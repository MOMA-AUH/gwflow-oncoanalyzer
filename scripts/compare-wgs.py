"""Compare paired ORANGE reports and exact PASS alleles from the same GRCh38 pair."""

import argparse
import gzip
import json
from pathlib import Path


def alleles(path):
    calls = set()
    with gzip.open(path, "rt") as stream:
        samples = None
        for line in stream:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif not line.startswith("#"):
                chrom, pos, _, ref, alts, _, status, info, *_ = line.rstrip().split("\t")
                if status != "PASS":
                    continue
                end = next((field for field in info.split(";") if field.startswith("END=")), None)
                for alt in alts.split(","):
                    calls.add((chrom, int(pos), ref, alt, end if alt.startswith("<") else None))
    if not samples:
        raise ValueError(f"No sample header in {path}")
    return sorted(samples), calls


def overlap(actual, upstream):
    common = len(actual & upstream)
    union = len(actual | upstream)
    return {"shared": common, "workflow_only": len(actual) - common,
            "upstream_only": len(upstream) - common, "jaccard": common / union if union else None}


def summary(report):
    fit = report["purple"]["fit"]
    cuppa = report.get("cuppa") or {}
    return {
        "qc": fit["qc"]["status"],
        "purity": fit["purity"],
        "ploidy": fit["ploidy"],
        "segments": fit["qc"]["totalCopyNumberSegments"],
        "hr_status": (report.get("chord") or {}).get("hrStatus"),
        "cuppa_top": (cuppa.get("bestPrediction") or {}).get("cancerType"),
        "signature_allocations": report.get("sigAllocations"),
    }


def compare(workflow_json, upstream_json, workflow_purple, upstream_purple):
    actual, upstream = (json.loads(path.read_text()) for path in (workflow_json, upstream_json))
    for key in ("sampleId", "referenceId", "refGenomeVersion", "experimentType"):
        if not actual[key] or actual[key] != upstream[key]:
            raise ValueError(f"Missing or mismatched {key}")
    if actual["refGenomeVersion"] != "V38" or actual["experimentType"] != "WHOLE_GENOME":
        raise ValueError("Expected GRCh38 whole genomes")
    if actual["sampleId"] == actual["referenceId"] or Path(actual["sampleId"]).name != actual["sampleId"]:
        raise ValueError("Expected distinct sample IDs and a valid tumor filename")
    result = {"workflow": summary(actual), "upstream": summary(upstream)}
    for kind in ("somatic", "germline", "sv", "sv.germline"):
        name = f'{actual["sampleId"]}.purple.{kind}.vcf.gz'
        samples, calls = alleles(workflow_purple / name)
        other_samples, reference = alleles(upstream_purple / name)
        if samples != other_samples or set(samples) != {actual["sampleId"], actual["referenceId"]}:
            raise ValueError(f"Mismatched samples for {kind}")
        result[kind] = overlap(calls, reference)

    def fusions(report):
        return {(row["geneUp"], row["geneDown"]) for row in report["linx"]["fusions"]}

    result["fusion_pairs"] = overlap(fusions(actual), fusions(upstream))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workflow_json", "upstream_json", "workflow_purple", "upstream_purple"):
        parser.add_argument(name, type=Path)
    print(json.dumps(compare(**vars(parser.parse_args())), indent=2, allow_nan=False))
