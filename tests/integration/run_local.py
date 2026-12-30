"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import runpy
import shutil
import subprocess
import sys
import time
from zipfile import ZipFile
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
GROUP = "oncoanalyzer__group_A"
REDUX = (f"{GROUP}/tumor_redux", f"{GROUP}/normal_redux")
BAMTOOLS = (f"{GROUP}/tumor_bamtools", f"{GROUP}/normal_bamtools")
METRICS = ("summary", "coverage", "flag_counts", "frag_length", "partition_stats",
           "gene_coverage", "exon_coverage")
COBALT = f"{GROUP}/cobalt"
AMBER = f"{GROUP}/amber"
PAVE = (f"{GROUP}/pave_somatic", f"{GROUP}/pave_germline")
ESVEE = f"{GROUP}/esvee"
LINX = f"{GROUP}/linx"
LINX_GERMLINE = f"{GROUP}/linx_germline"
PLOTS = f"{GROUP}/linx_visualize"
SAGE = (f"{GROUP}/sage_somatic", f"{GROUP}/sage_germline")
PURPLE = f"{GROUP}/purple"
QSEE = f"{GROUP}/qsee"
CHORD = f"{GROUP}/chord"
SIGS = f"{GROUP}/sigs"
CUPPA = f"{GROUP}/cuppa"
INTERPRETATION = (CHORD, SIGS, CUPPA)
ORANGE = f"{GROUP}/orange"
CHECK = "check_ratios"


def gwflow(*args):
    print("gwflow", *args, flush=True)
    capture = "--json" in args
    result = subprocess.run([GWFLOW, "-b", "local", *args], text=True,
                            stdout=subprocess.PIPE, stderr=None if capture else subprocess.STDOUT)
    if not capture or result.returncode:
        print(result.stdout, flush=True)
    result.check_returncode()
    return result.stdout


def run(expected, *selectors, force=False):
    output = gwflow("run", *selectors, "--plain", *(["--force"] if force else []))
    receipt = f"Submitted {expected} jobs across" if expected else "No new jobs were submitted."
    assert receipt in output, output
    gwflow("wait", *selectors, "--interval", "2", "--timeout", "1200")
    rows = json.loads(gwflow("status", "*", "--json"))["tasks"]
    attempts = {row["name"]: row["attempt_id"] for row in rows}
    assert attempts.keys() == {GROUP, *REDUX, *BAMTOOLS, COBALT, AMBER, *SAGE, *PAVE, ESVEE, PURPLE, LINX, LINX_GERMLINE, PLOTS, QSEE, *INTERPRETATION, ORANGE, CHECK}, attempts
    return attempts


def changed(before, after):
    return {name for name in after if after[name] != before[name]}


def check_sage_inputs(data):
    def actions():
        rows = json.loads(gwflow("status", *SAGE, "--json"))["tasks"]
        return {row["name"]: row["next_action"] for row in rows}

    reusable = dict.fromkeys(SAGE, "reuse")
    assert actions() == reusable
    for name in ("drivers.tsv", "ensembl_gene_data.csv", "ensembl_trans_exon_data.csv"):
        path = data / name
        # Restore the original file and timestamps before checking the next input.
        original = path.rename(path.with_suffix(".original"))
        try:
            path.write_bytes(original.read_bytes() + b"\n")
            assert actions() == dict.fromkeys(SAGE, "run"), name
        finally:
            original.replace(path)
        assert actions() == reusable, name


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_frequencies(table):
    with gzip.open(table, "rt") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [int(r["position"]) for r in rows] == [
        33599202, 36072523, 42085298, 43802295, 45175958, 46117422
    ], rows
    for row in rows:
        assert row["chromosome"] == "chr21"
        assert int(row["normalDepth"]) > 0 and int(row["tumorDepth"]) > 0
        assert 0 < float(row["normalBAF"]) < 1 and 0 < float(row["tumorBAF"]) < 1
    return len(rows)


PURPLE_PLOTS = ("circos", "input", "copynumber", "map", "purity.range",
                "somatic.clonality", "somatic.rainfall", "somatic")


def check_purple(directory):
    def rows(suffix):
        with (directory / f"tumour.purple.{suffix}").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    fit, = rows("purity.tsv")
    assert fit["runMode"] == "TUMOR_GERMLINE"
    assert 0 < float(fit["purity"]) <= 1 and 0 < float(fit["ploidy"]) <= 8
    segments = rows("cnv.somatic.tsv")
    assert segments and all(row["chromosome"] == "chr21" for row in segments)
    assert any(int(row["bafCount"]) and int(row["depthWindowCount"]) for row in segments)
    gene, = rows("cnv.gene.tsv")
    assert (gene["gene"], gene["chromosome"]) == ("TEST21", "chr21")
    assert 0 <= float(gene["minCopyNumber"]) <= float(gene["maxCopyNumber"])
    with (directory / "tumour.purple.qc").open() as stream:
        qc = dict(csv.reader(stream, delimiter="\t"))
    assert qc["QCStatus"] == "PASS" and int(qc["CopyNumberSegments"]) == len(segments)
    for mode in ("somatic", "germline"):
        with (directory / f"tumour.purple.driver.catalog.{mode}.tsv").open() as stream:
            assert {"gene", "driver"} <= set(stream.readline().strip().split("\t"))
    for kind in ("somatic", "germline", "sv", "sv.germline"):
        path = directory / f"tumour.purple.{kind}.vcf.gz"
        with gzip.open(path, "rt") as stream:
            assert any(line.startswith("#CHROM") for line in stream)
        with gzip.open(str(path) + ".tbi", "rb") as stream:
            assert stream.read(4) == b"TBI\x01"
    assert any(row["chromosome"] == "21" and row["arm"] == "Q" for row in rows("chromosome_arm.tsv"))
    with (directory / "tumour.purple.germline_amp_del.tsv").open() as stream:
        assert {"gene", "germlineStatus", "reportedStatus"} <= set(stream.readline().split())
    for suffix in PURPLE_PLOTS:
        path = directory / "plot" / f"tumour.{suffix}.png"
        with path.open("rb") as stream:
            assert stream.read(8) == b"\x89PNG\r\n\x1a\n", path
            assert stream.read(8).endswith(b"IHDR"), path
            assert all(int.from_bytes(stream.read(4), "big") > 0 for _ in range(2)), path
    return len(segments)


def check_metrics(results):
    paths = []
    for task, sample, reads in zip(BAMTOOLS, ("tumour", "normal"), (535442, 533472), strict=True):
        files = {key: results / task / f"{sample}.bam_metric.{key}.tsv" for key in METRICS}
        assert all(path.stat().st_size for path in files.values())
        with files["summary"].open() as stream:
            summary, = csv.DictReader(stream, delimiter="\t")
        assert int(summary["TotalReads"]) == reads, (sample, summary)
        assert files["flag_counts"].read_text().startswith(f"{reads} + 0 in total")
        for key in ("gene_coverage", "exon_coverage"):
            with files[key].open() as stream:
                row, = csv.DictReader(stream, delimiter="\t")
            assert (row["GeneName"], row["Chromosome"]) == ("TEST21", "chr21")
            if key == "exon_coverage":
                assert int(row["MedianDepth"]) > 0
        paths.extend(files.values())
    return paths


def check_quality_tables(results):
    duplicates = results / REDUX[0] / "tumour.redux.duplicate_freq.tsv"
    with duplicates.open() as stream:
        counts = list(csv.DictReader(stream, delimiter="\t"))
    assert any(int(row["DuplicateReadCount"]) == 1 and int(row["Frequency"]) > 0 for row in counts)
    medians = [results / COBALT / f"{name}.cobalt.gc.median.tsv" for name in ("tumour", "normal")]
    for path in medians:
        with path.open() as stream:
            assert stream.readline().strip() == "#sampleMean\tsampleMedian"
            assert all(float(value) > 0 for value in stream.readline().split())
            assert stream.readline().strip() == "#gcBucket\tmedian"
    discordant = results / ESVEE / "tumour.esvee.prep.disc_stats.tsv"
    with discordant.open() as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert int(row["TotalReads"]) > 0 and int(row["Translocation"]) == 0
    return [duplicates, *medians, discordant]


def check_qsee(results):
    folder = results / QSEE
    status = folder / "tumour.qsee.status.tsv.gz"
    data = folder / "tumour.qsee.vis.data.tsv.gz"
    pdf = folder / "tumour.qsee.vis.report.pdf"
    png = folder / "tumour.qsee.vis.report.png"
    with gzip.open(status, "rt") as stream:
        coverage = {r["SampleId"]: r["QcStatus"] for r in csv.DictReader(stream, delimiter="\t")
                    if r["FeatureName"] == "MEAN_COVERAGE"}
    # These simulated reads cover chromosome 21 only.
    assert coverage == {"tumour": "WARN", "normal": "WARN"}
    with gzip.open(data, "rt") as stream:
        metrics = list(csv.DictReader(stream, delimiter="\t"))
    assert {r["SourceTool"] for r in metrics} == {"BAM_METRICS", "COBALT", "ESVEE", "PURPLE", "REDUX"}
    assert {(r["SampleId"], r["SampleType"]) for r in metrics} == {("tumour", "TUMOR"), ("normal", "NORMAL")}
    for sample in ("tumour", "normal"):
        features = {row["FeatureType"] for row in metrics if row["SampleId"] == sample}
        assert {"BQR_PER_ORIG_QUAL", "MS_INDEL_ERROR_RATES", "MS_INDEL_ERROR_BIAS"} <= features
    assert pdf.read_bytes().startswith(b"%PDF-")
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    return [status, data, pdf, png]


def check_calibration(results):
    paths = []
    for task, name in zip(REDUX, ("tumour", "normal"), strict=True):
        for suffix in ("bqr.tsv", "jitter_params.tsv", "ms_table.tsv.gz"):
            path = results / task / f"{name}.redux.{suffix}"
            with (gzip.open if suffix.endswith(".gz") else open)(path, "rt") as stream:
                assert next(stream).strip() and next(stream).strip(), path
            paths.append(path)
    return paths


def check_interpretation(results):
    contexts = results / CHORD / "tumour.chord.mutation_contexts.tsv"
    prediction = results / CHORD / "tumour.chord.prediction.tsv"
    allocation = results / SIGS / "tumour.sig.allocation.tsv"
    counts = results / SIGS / "tumour.sig.snv_counts.csv"
    features = results / CUPPA / "tumour.cuppa_data.tsv.gz"
    summary = results / CUPPA / "tumour.cuppa.pred_summ.tsv"
    data = results / CUPPA / "tumour.cuppa.vis_data.tsv"
    plot = results / CUPPA / "tumour.cuppa.vis.png"
    with contexts.open() as stream:
        context, = csv.DictReader(stream, delimiter="\t")
    assert context["sample_id"] == "tumour"
    with prediction.open() as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert row["sample"] == "tumour" and row["hr_status"] == "cannot_be_determined"
    with counts.open() as stream:
        buckets = list(csv.DictReader(stream))
    assert len(buckets) == 96 and all(int(row["tumour"]) == 0 for row in buckets)
    assert allocation.read_text().split() == ["signature", "allocation", "percent"]
    with gzip.open(features, "rt") as stream:
        assert any("event.trait" in line for line in stream)
    with summary.open() as stream:
        combined, = [r for r in csv.DictReader(stream, delimiter="\t") if r["clf_name"] == "dna_combined"]
    assert combined["sample_id"] == "tumour" and 0 <= float(combined["pred_prob_1"]) <= 1
    with data.open() as stream:
        assert next(csv.DictReader(stream, delimiter="\t"))["sample_id"] == "tumour"
    assert plot.read_bytes().startswith(b"\x89PNG")
    return [contexts, prediction, allocation, counts, features, summary, data, plot]


def check_orange(results):
    folder = results / ORANGE
    pdf = folder / "tumour.orange.pdf"
    data = folder / "tumour.orange.json"
    bundle = folder / "tumour.orange.zip"
    assert pdf.read_bytes().startswith(b"%PDF-")
    report = json.loads(data.read_text())
    assert (report["sampleId"], report["referenceId"]) == ("tumour", "normal")
    assert report["experimentType"] == "WHOLE_GENOME" and report["refGenomeVersion"] == "V38"
    assert report["purple"]["fit"]["qc"]["totalCopyNumberSegments"] > 0
    assert report["linx"]["fusions"] == []
    plots = report["plots"]
    assert plots["linxDriverPlots"] == []
    assert plots["qSeePlot"] == "/plot/tumour.qsee.vis.report.png"
    images = {path.lstrip("/") for path in plots.values() if isinstance(path, str)}
    assert report["chord"]["hrStatus"] == "CANNOT_BE_DETERMINED"
    assert report["sigAllocations"] == []
    assert report["cuppa"]["mode"] == "WGS"
    with (results / CUPPA / "tumour.cuppa.pred_summ.tsv").open() as stream:
        top, = [r for r in csv.DictReader(stream, delimiter="\t") if r["clf_name"] == "dna_combined"]
    predictions = report["cuppa"]["predictions"]
    assert any(p["cancerType"] == top["pred_class_1"]
               and abs(p["likelihood"] - float(top["pred_prob_1"])) < 1e-6 for p in predictions)
    assert plots["cuppaSummaryPlot"] == "/plot/tumour.cuppa.vis.png"
    assert len(images) == 10
    with ZipFile(bundle) as archive:
        assert set(archive.namelist()) == {pdf.name, data.name, "versions.json", "pipeline_version.txt", *images}
        assert archive.read(pdf.name) == pdf.read_bytes()
        assert archive.read(data.name) == data.read_bytes()
        assert archive.read("pipeline_version.txt").decode().strip() == version("gwflow-oncoanalyzer")
        versions = json.loads(archive.read("versions.json"))
        assert versions["pipeline_version"] == version("gwflow-oncoanalyzer")
        assert versions["hmftools-orange"] == "5.0.3"
        for package in ("gwflow", "gwflow-hmftools-orange"):
            assert versions[package] == version(package)
        for image in images:
            source = {
                plots["qSeePlot"].lstrip("/"): results / QSEE,
                plots["cuppaSummaryPlot"].lstrip("/"): results / CUPPA,
            }.get(image, results / PURPLE / "plot")
            assert archive.read(image) == (source / Path(image).name).read_bytes()
    return [pdf, data, bundle]


def exercise(work):
    analysis = runpy.run_path(str(work / "workflow.py"))["analysis"]
    assert set(analysis.outputs) == {
        *(f"{role}_bamtools_{key}" for role in ("tumor", "normal") for key in METRICS),
        "read_depth_ratios", "b_allele_frequencies", "purity",
        *(f"{role}_redux_{key}" for role in ("tumor", "normal") for key in ("bqr", "jitter_params", "ms_table")),
        "chord_prediction", "chord_mutation_contexts", "sigs_allocation", "sigs_snv_counts",
        "cuppa_features", "cuppa_predictions", "cuppa_vis_data", "cuppa_plot",
        "orange_pdf", "orange_json", "orange_bundle",
        "qsee_status", "qsee_vis_data", "qsee_report_pdf", "qsee_report_png",
        "tumor_redux_duplicate_frequency", "tumor_gc_medians", "normal_gc_medians", "esvee_discordant_stats",
        "pave_somatic_vcf", "pave_somatic_tbi", "pave_germline_vcf", "pave_germline_tbi",
        "somatic_drivers", "germline_drivers", "somatic_vcf", "somatic_tbi",
        "germline_vcf", "germline_tbi", "somatic_sv_vcf", "somatic_sv_tbi",
        "germline_sv_vcf", "germline_sv_tbi",
        "linx_svs", "linx_clusters", "linx_links", "linx_breakends", "linx_fusions",
        "linx_drivers", "linx_driver_catalog", "purple_segments", "linx_reportable_plots",
        "linx_vis_sv_data", "linx_vis_gene_exon", "linx_vis_segments", "linx_vis_fusion",
        "linx_vis_protein_domain", "linx_vis_copy_number",
        "linx_germline_svs", "linx_germline_clusters", "linx_germline_links",
        "linx_germline_breakends", "linx_germline_disruptions", "linx_germline_driver_catalog",
        "esvee_somatic_vcf", "esvee_somatic_tbi", "esvee_germline_vcf", "esvee_germline_tbi",
        "esvee_unfiltered_vcf", "esvee_unfiltered_tbi",
        "sage_somatic_vcf", "sage_somatic_tbi", "sage_germline_vcf", "sage_germline_tbi",
        "somatic_copy_numbers", "gene_copy_numbers", "purple_qc",
        "chromosome_arm_copy_numbers", "germline_amp_del", "plot_circos", "plot_input",
        "plot_copy_number", "plot_minor_allele", "plot_purity_range", "plot_clonality",
        "plot_rainfall", "plot_variant_copy_number",
    }
    results = work / "results"
    ratios = results / COBALT / "tumour.cobalt.ratio.tsv.gz"
    frequencies = results / AMBER / "tumour.amber.baf.tsv.gz"
    internal = [results / AMBER / f"tumour.amber.{suffix}" for suffix in ("qc", "baf.pcf")]
    internal.extend(results / COBALT / f"{sample}.cobalt.ratio.pcf" for sample in ("tumour", "normal"))
    purple = [results / PURPLE / f"tumour.purple.{suffix}"
              for suffix in ("purity.tsv", "cnv.somatic.tsv", "cnv.gene.tsv", "qc",
                             "chromosome_arm.tsv", "germline_amp_del.tsv", "segment.tsv")]
    purple.extend(results / PURPLE / "plot" / f"tumour.{suffix}.png" for suffix in PURPLE_PLOTS)
    for mode in ("somatic", "germline"):
        purple.append(results / PURPLE / f"tumour.purple.driver.catalog.{mode}.tsv")
    for kind in ("somatic", "germline", "sv", "sv.germline"):
        vcf = results / PURPLE / f"tumour.purple.{kind}.vcf.gz"
        purple.extend([vcf, Path(str(vcf) + ".tbi")])
    windows = results / CHECK / "windows.txt"
    alignments = [results / task / f"{sample}.redux.bam{suffix}"
                  for task, sample in zip(REDUX, ("tumour", "normal"))
                  for suffix in ("", ".bai")]
    originals = [*sorted((work / "data").glob("*")), work / "chr21.test.vcf",
                 work / "qsee.cohort.percentiles.tsv.gz", work / "signatures.csv",
                 work / "test-classifier.pickle.gz"]
    inputs = {path: digest(path) for path in originals if path.is_file()}
    first = run(62, GROUP)
    check_sage_inputs(work / "data")
    calibration = check_calibration(results)
    interpretation = check_interpretation(results)
    final_report = check_orange(results)
    quality = check_qsee(results)
    metrics = check_metrics(results)
    quality_tables = check_quality_tables(results)
    plot_archive = results / PLOTS / "tumour.linx.reportable.zip"
    with ZipFile(plot_archive) as archive:
        # The simulated pair has no reportable clusters.
        assert not archive.namelist()
    reports = [plot_archive]
    for suffix, column in (("fusion", "fivePrimeBreakendId"), ("breakend", "svId"),
                           ("svs", "vcfIdStart"), ("clusters", "clusterId"),
                           ("links", "chainId"), ("drivers", "eventType"), ("driver.catalog", "gene"),
                           ("vis_copy_number", "CopyNumber"), ("vis_gene_exon", "Gene"),
                           ("vis_fusion", "Reportable"), ("vis_protein_domain", "Info"),
                           ("vis_segments", "ClusterId"), ("vis_sv_data", "SvId")):
        report = results / LINX / f"tumour.linx.{suffix}.tsv"
        with report.open() as stream:
            assert column in stream.readline().strip().split("\t"), report
        reports.append(report)
    for suffix, column in (("disruption", "positionStart"), ("breakend", "svId"),
                           ("svs", "vcfIdStart"), ("clusters", "clusterId"),
                           ("links", "chainId"), ("driver.catalog", "gene")):
        report = results / LINX_GERMLINE / f"tumour.linx.germline.{suffix}.tsv"
        with report.open() as stream:
            assert column in stream.readline().strip().split("\t"), report
        reports.append(report)
    variants = []
    call_sets = [(job, *job.split("/")[-1].split("_")) for job in (*SAGE, *PAVE)]
    call_sets.extend((ESVEE, "esvee", kind) for kind in ("somatic", "germline", "unfiltered"))
    for job, tool, mode in call_sets:
        vcf = results / job / f"tumour.{tool}.{mode}.vcf.gz"
        index = Path(str(vcf) + ".tbi")
        variants.extend([vcf, index])
        with gzip.open(vcf, "rt") as stream:
            headers = [row for row in stream if row.startswith("#")]
            header = headers[-1]
            assert header.startswith("#CHROM")
            if tool == "pave":
                assert any(row.startswith("##INFO=<ID=PAVE_TI,") for row in headers)
            samples = ["normal", "tumour"] if tool == "esvee" or mode == "somatic" else ["tumour", "normal"]
            assert header.strip().split("\t")[-2:] == samples
        with gzip.open(index, "rb") as stream:
            assert stream.read(4) == b"TBI\x01"
    assert all(first[name] for name in (*REDUX, *BAMTOOLS, COBALT, AMBER, *SAGE, *PAVE, ESVEE, PURPLE, LINX, LINX_GERMLINE, PLOTS, QSEE, *INTERPRETATION, ORANGE, GROUP))
    assert first[CHECK] is None and not windows.exists()
    sites = check_frequencies(frequencies)
    segments = check_purple(results / PURPLE)
    protected = inputs | {path: digest(path) for path in [ratios, frequencies, *purple, *variants, *reports, *metrics, *quality_tables, *quality, *calibration, *interpretation, *final_report]}
    before = {path: digest(path) for path in [*alignments, *internal]}

    gwflow("clean", GROUP)
    assert all(digest(path) == value for path, value in (protected | before).items())
    gwflow("clean", GROUP, "--delete")

    def verify_cleanup():
        assert all(digest(path) == value for path, value in protected.items())
        assert all(not path.exists() for path in before)
        assert not list((work / "work").rglob("*.redux.bam*"))

    verify_cleanup()
    checked = run(3)
    assert changed(first, checked) == {CHECK}
    paired_windows = int(windows.read_text())
    assert paired_windows > 0
    print(f"Paired positive finite windows: {paired_windows}", flush=True)
    verify_cleanup()
    assert run(0) == checked
    verify_cleanup()

    # No alignments are needed to regenerate either report after cleanup.
    rendered = run(3, ORANGE, force=True)
    assert changed(checked, rendered) == {ORANGE}
    check_orange(results)
    # The PDF creation date can change during a rerun.
    protected.update({path: digest(path) for path in final_report})
    verify_cleanup()

    assessed = run(3, QSEE, force=True)
    assert changed(rendered, assessed) == {QSEE}
    check_qsee(results)
    assert all(not path.exists() for path in before)
    assert all(digest(path) == value for path, value in protected.items() if path not in quality)

    recovered = run(9, COBALT, force=True)
    assert changed(assessed, recovered) == {*REDUX, COBALT}
    assert all(path.is_file() for path in alignments)
    repeated = run(3, COBALT, force=True)
    assert changed(recovered, repeated) == {COBALT}
    assert digest(frequencies) == protected[frequencies]
    ratio_digest = digest(ratios)
    refreshed = run(3, AMBER, force=True)
    assert changed(repeated, refreshed) == {AMBER}
    assert check_frequencies(frequencies) == sites
    assert digest(ratios) == ratio_digest
    assert all(path.is_file() for path in alignments) and ratios.is_file()
    assert all(digest(path) == value for path, value in inputs.items())
    assert all(digest(path) == protected[path] for path in purple)
    # Regenerating both alignments invalidated the calls used by PURPLE.
    refitted = run(18, PURPLE, force=True)
    assert changed(refreshed, refitted) == {*SAGE, *PAVE, ESVEE, PURPLE}
    assert check_purple(results / PURPLE) == segments
    repeated_fit = run(3, PURPLE, force=True)
    assert changed(refitted, repeated_fit) == {PURPLE}
    assert check_purple(results / PURPLE) == segments
    assert all(digest(path) == protected[path] for path in reports)
    interpreted = run(3, LINX, force=True)
    assert changed(repeated_fit, interpreted) == {LINX}
    germline = run(3, LINX_GERMLINE, force=True)
    assert changed(interpreted, germline) == {LINX_GERMLINE}
    plotted = run(3, PLOTS, force=True)
    assert changed(germline, plotted) == {PLOTS}
    with ZipFile(plot_archive) as archive:
        assert not archive.namelist()
    assert all(report.stat().st_size for report in reports)
    assert all(digest(path) == protected[path] for path in metrics)
    previous = plotted
    forced = {}
    for task in BAMTOOLS:
        # Partition timing can change in a newly generated report.
        other = {p: digest(p) for p in metrics if p.parent != results / task}
        current = run(3, task, force=True)
        assert changed(previous, current) == {task}
        assert all(digest(path) == value for path, value in other.items())
        check_metrics(results)
        forced[task] = current
        previous = current
    check_quality_tables(results)
    updated = run(3, QSEE, force=True)
    assert changed(previous, updated) == {QSEE}
    check_qsee(results)
    check_calibration(results)
    previous = updated
    for task in INTERPRETATION:
        current = run(3, task, force=True)
        assert changed(previous, current) == {task}
        previous = current
    check_interpretation(results)
    repeated_report = run(3, ORANGE, force=True)
    assert changed(previous, repeated_report) == {ORANGE}
    check_orange(results)
    assert all(digest(path) == value for path, value in inputs.items())
    return {"orange_force": rendered, "orange_repeat": repeated_report,
            "orange_sha256": {path.name: digest(path) for path in final_report},
            "qsee_force": assessed, "qsee_repeat": updated,
            "bamtools_force": forced, "plot_force": plotted, "linx_germline_force": germline, "linx_force": interpreted, "outputs": sorted(analysis.outputs),
            "purple_segments": segments, "purple_force": refitted, "purple_repeat": repeated_fit,
            "paired_windows": paired_windows, "ratio_sha256": protected[ratios],
            "paired_sites": sites, "baf_sha256": protected[frequencies], "amber_force": refreshed,
            "initial": first, "after_cleanup": checked,
            "first_force": recovered, "second_force": repeated}


def setup(work):
    for name in ("workflow.py", "profile.toml", "check_ratios.py", "chr21.test.vcf",
                 "signatures.csv", "test-classifier.pickle.gz", "qsee.cohort.percentiles.tsv.gz"):
        shutil.copy(ROOT / "example" / name, work)
    subprocess.run(["bash", ROOT / "example/prepare.sh"], check=True)
    data = work / "data"
    assert (data / "high_confidence.bed").is_file()
    assert not list(data.glob("panel.bed*")) and not list(data.glob("ActionableCodingPanel*.bed*"))
    package = files("gwflow_oncoanalyzer")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-oncoanalyzer"),
        "sage": version("gwflow-hmftools-sage"),
        "local_images": {name: digest(Path(os.environ[name])) for name in ("REDUX_SIF", "BAMTOOLS_SIF", "COBALT_SIF", "AMBER_SIF", "SAGE_SIF", "PAVE_SIF", "ESVEE_SIF", "LINX_SIF", "PURPLE_SIF", "QSEE_SIF", "CHORD_SIF", "SIGS_SIF", "CUPPA_SIF", "ORANGE_SIF")
                         if name in os.environ},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    if not os.access(GWFLOW, os.X_OK):
        parser.error("Install gwflow in the active Python environment")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    os.environ["GWFLOW_IMAGE_CACHE"] = str(work / "image-cache")
    evidence = setup(work)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "4", "--max-memory", "10g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
