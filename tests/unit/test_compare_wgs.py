import gzip
import json
import runpy
import tempfile
import unittest
from pathlib import Path

compare = runpy.run_path(Path(__file__).resolve().parents[2] / "scripts/compare-wgs.py")["compare"]


class WgsComparisonTests(unittest.TestCase):
    def test_exact_pass_alleles_empty_sets_and_mismatched_pairs(self):
        with tempfile.TemporaryDirectory() as work:
            left, right = (Path(work) / name for name in ("left", "right"))
            report = dict(sampleId="T", referenceId="N", refGenomeVersion="V38", experimentType="WHOLE_GENOME",
                          purple={"fit": {"purity": 0.5, "ploidy": 2, "qc": {"status": ["PASS"],
                                             "totalCopyNumberSegments": 2}}}, linx={"fusions": []})
            for folder in (left, right):
                folder.mkdir()
                (folder / "report.json").write_text(json.dumps(report))
                for kind in ("somatic", "germline", "sv", "sv.germline"):
                    with gzip.open(folder / f"T.purple.{kind}.vcf.gz", "wt") as out:
                        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\tT\n")
                        if kind == "somatic":
                            alt = "C,G" if folder == left else "C"
                            out.write(f"chr1\t1\t.\tA\t{alt}\t50\tPASS\t.\tGT\t0/0\t0/1\n")
                            out.write("chr2\t2\t.\tT\tA\t10\tPON\t.\tGT\t0/0\t0/1\n")
            args = left / "report.json", right / "report.json", left, right
            results = compare(*args)
            self.assertEqual(results["somatic"]["jaccard"], 0.5)
            self.assertEqual(results["somatic"]["workflow_only"], 1)
            self.assertIsNone(results["sv"]["jaccard"])
            (right / "report.json").write_text(json.dumps(report | {"referenceId": "other"}))
            with self.assertRaisesRegex(ValueError, "referenceId"):
                compare(*args)
