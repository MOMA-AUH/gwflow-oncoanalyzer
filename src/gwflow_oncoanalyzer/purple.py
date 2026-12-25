"""Paired PURPLE 4.4 copy-number analysis using the two profiler Tasks."""

import shlex
from dataclasses import dataclass
from pathlib import Path

from gwflow import Task, task_template
from gwflow_hmftools_amber.resources import job_budget

# nf-core/oncoanalyser 3.0.1 uses BioContainers hmftools-purple:4.4--hdfd78af_0.
_IMAGE = ("docker://quay.io/biocontainers/hmftools-purple@sha256:"
          "9ee3473515eb93c085d97c1e3a22a618f2747bdf10e4705c258fe89b2b15df14")


@dataclass(frozen=True)
class PurpleReference:
    """GRCh38 HMF Ensembl cache files used for gene copy numbers."""

    gene_data: str | Path
    trans_exon_data: str | Path

    def __post_init__(self):
        for name in ("gene_data", "trans_exon_data"):
            path = getattr(self, name)
            if not isinstance(path, (str, Path)) or not Path(path).name:
                raise ValueError(f"{name} must be a file path")


@task_template
def purple(*, tumor, normal, amber, cobalt, genome, gc_profile, reference, resources, image):
    """Fit purity and copy number from paired AMBER and COBALT outputs."""
    options, heap_mib = job_budget(resources)
    staged = {
        f"amber/{tumor}.amber.baf.tsv.gz": amber["b_allele_frequencies"],
        f"amber/{tumor}.amber.baf.pcf": amber["tumor_segments"],
        f"amber/{tumor}.amber.qc": amber["quality_control"],
        f"cobalt/{tumor}.cobalt.ratio.tsv.gz": cobalt["read_depth_ratios"],
        f"cobalt/{tumor}.cobalt.ratio.pcf": cobalt["tumor_segments"],
        f"cobalt/{normal}.cobalt.ratio.pcf": cobalt["normal_segments"],
        "reference.fa": genome.fasta,
        "reference.fa.fai": genome.fai,
        "reference.dict": genome.sequence_dict,
        "gc_profile.cnp": gc_profile,
        "ensembl/ensembl_gene_data.csv": reference.gene_data,
        "ensembl/ensembl_trans_exon_data.csv": reference.trans_exon_data,
    }
    outputs = {
        "purity": f"{tumor}.purple.purity.tsv",
        "somatic_copy_numbers": f"{tumor}.purple.cnv.somatic.tsv",
        "gene_copy_numbers": f"{tumor}.purple.cnv.gene.tsv",
        "purple_qc": f"{tumor}.purple.qc",
    }
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=image or _IMAGE, **options)
    target << shlex.join([
        "purple", f"-Xmx{heap_mib}m", "-tumor", tumor, "-reference", normal,
        "-amber_dir", "amber", "-cobalt_dir", "cobalt",
        "-ref_genome", "reference.fa", "-ref_genome_version", str(genome.genome_version),
        "-gc_profile", "gc_profile.cnp", "-ensembl_data_dir", "ensembl",
        "-threads", str(options["cores"]), "-no_charts", "-output_dir", "./",
    ])
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
