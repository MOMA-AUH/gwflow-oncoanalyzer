import os
import shlex
import tomllib
from pathlib import Path

from gwflow import Task, Workflow, shell, task_template
from gwflow_oncoanalyzer import (
    CobaltReference, CramSample, EsveeAnnotations, LinxAnnotations, PaveAnnotations, PurpleReference,
    ReduxReference, SagePanel, oncoanalyzer,
)


@task_template
def check_ratios(table):
    task = Task(inputs=[table])
    target = task.target("count", inputs=task.inputs, outputs=["windows.txt"])
    program = Path(__file__).with_name("check_ratios.py").read_text()
    target << shell(shlex.join(["python", "-Ic", program]) + " {table} > windows.txt", table=table)
    task.retain("paired_windows", source=target.output("windows.txt"), path="windows.txt")
    return task


profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
# All tools run. These variables only override their released images.
images = {tool: os.environ[key] for tool in ("redux", "cobalt", "amber", "purple", "sage", "pave", "esvee", "linx", "bamtools", "qsee", "chord", "sigs", "cuppa", "orange")
          if (key := f"{tool.upper()}_SIF") in os.environ}
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
analysis = gwf.task(
    oncoanalyzer(
        tumor=CramSample("tumour", "data/tumour.cram", "data/tumour.cram.crai"),
        normal=CramSample("normal", "data/normal.cram", "data/normal.cram.crai"),
        redux_reference=ReduxReference("data/chr21.fa", "data/chr21.fa.fai", "data/chr21.dict", 38),
        cobalt_reference=CobaltReference("data/chr21.cnp", 38),
        amber_loci="chr21.test.vcf",
        purple_reference=PurpleReference(
            gene_data="data/ensembl_gene_data.csv",
            trans_exon_data="data/ensembl_trans_exon_data.csv",
        ),
        sage_panel=SagePanel(high_confidence="data/high_confidence.bed",
                             somatic_hotspots="data/somatic.vcf", germline_hotspots="data/germline.vcf"),
        msi_jitter_sites="data/sites.tsv.gz",
        signatures="signatures.csv",
        cuppa_classifier="test-classifier.pickle.gz",
        pave_annotations=PaveAnnotations(
            "data/clinvar.vcf", "data/map.bed", "data/gnomad.csv", "data/block.bed", "data/block.vcf",
        ),
        esvee_annotations=EsveeAnnotations(
            "data/pon.bed", "data/pon.bedpe", "data/hotspots.bedpe", "data/repeats.fa", "data/unmap.tsv",
        ),
        sage_pon="data/pon.tsv",
        driver_panel="data/drivers.tsv",
        qsee_cohort_percentiles="qsee.cohort.percentiles.tsv.gz",
        linx_annotations=LinxAnnotations(
            "data/ensembl_protein_features.csv", "data/ensembl_trans_splice_data.csv", "data/fusions.csv",
        ),
        bwa_image=None,  # Build the BWA-MEM index for this small simulated reference.
        resources=profile["resources"],
        images=images or None,
    ),
    key="group_A",
)
chord_prediction = analysis.outputs["chord_prediction"]
signature_allocations = analysis.outputs["sigs_allocation"]
cuppa_predictions = analysis.outputs["cuppa_predictions"]
orange_pdf = analysis.outputs["orange_pdf"]
orange_json = analysis.outputs["orange_json"]
orange_bundle = analysis.outputs["orange_bundle"]
quality_report = analysis.outputs["qsee_report_pdf"]
quality_tables = {name: analysis.outputs[name] for name in (
    "tumor_redux_duplicate_frequency", "tumor_gc_medians", "normal_gc_medians", "esvee_discordant_stats",
)}
tumor_summary = analysis.outputs["tumor_bamtools_summary"]
normal_summary = analysis.outputs["normal_bamtools_summary"]
plots = analysis.outputs["linx_reportable_plots"]
disruptions = analysis.outputs["linx_germline_disruptions"]
circos = analysis.outputs["plot_circos"]
chromosome_arms = analysis.outputs["chromosome_arm_copy_numbers"]
germline_events = analysis.outputs["germline_amp_del"]
gwf.task(check_ratios(analysis.outputs["read_depth_ratios"]))
