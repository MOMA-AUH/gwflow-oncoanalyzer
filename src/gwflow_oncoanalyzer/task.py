from collections.abc import Mapping
from pathlib import Path

from gwflow import CompositeTask, task_template
from gwflow_genomics import BamSample, CramSample
from gwflow_hmftools_amber import AmberReference, amber
from gwflow_hmftools_cobalt import CobaltReference, cobalt
from gwflow_hmftools_purple import PurpleReference, purple
from gwflow_hmftools_redux import ReduxReference, redux


def _check_keys(name, values, keys, *, required):
    if not isinstance(values, Mapping):
        raise TypeError(f"{name} must be a mapping")
    for key in values:
        if key not in keys:
            raise ValueError(f"Unknown {name} key {key!r}. Valid keys are {', '.join(keys)}")
    if required:
        missing = [key for key in keys if key not in values]
        if missing:
            raise ValueError(f"Missing {name} keys: {', '.join(missing)}")


@task_template
def oncoanalyzer(
    *,
    tumor: CramSample,
    normal: CramSample,
    redux_reference: ReduxReference,
    cobalt_reference: CobaltReference,
    resources: Mapping[str, Mapping],
    amber_loci: str | Path | None = None,
    purple_reference: PurpleReference | None = None,
    images: Mapping[str, str | Path] | None = None,
) -> CompositeTask:
    """Run paired depth profiling, optional AMBER, and optional PURPLE fitting."""
    if not isinstance(tumor, CramSample) or not isinstance(normal, CramSample):
        raise TypeError("tumor and normal must each be a CramSample")
    if not isinstance(redux_reference, ReduxReference) or not isinstance(cobalt_reference, CobaltReference):
        raise TypeError("Expected a ReduxReference and a CobaltReference")
    if amber_loci is not None and (not isinstance(amber_loci, (str, Path)) or not Path(amber_loci).name):
        raise ValueError("amber_loci must be a VCF file path")
    analyses = ("cobalt", "amber") if amber_loci is not None else ("cobalt",)
    if purple_reference is not None:
        if not isinstance(purple_reference, PurpleReference):
            raise TypeError("purple_reference must be a PurpleReference")
        if amber_loci is None:
            raise ValueError("PURPLE requires amber_loci")
        analyses += ("purple",)
    _check_keys("resources", resources, ("tumor_redux", "normal_redux", *analyses), required=True)
    if images is None:
        images = {}
    _check_keys("images", images, ("redux", *analyses), required=False)
    for tool, path in images.items():
        if not isinstance(path, (str, Path)) or not Path(path).is_absolute():
            raise ValueError(f"images[{tool!r}] must be an absolute SIF path")

    inputs = [
        tumor.cram, tumor.crai, normal.cram, normal.crai,
        redux_reference.fasta, redux_reference.fai, redux_reference.sequence_dict,
        cobalt_reference.gc_profile,
    ]
    if amber_loci is not None:
        inputs.append(amber_loci)
    if purple_reference is not None:
        inputs.extend([purple_reference.gene_data, purple_reference.trans_exon_data])
    task = CompositeTask(inputs=inputs)

    def process(sample, alias):
        child = task.task(
            redux(sample=sample, reference=redux_reference, resources=resources[alias],
                  image=images.get("redux")),
            alias=alias,
        )
        return BamSample(sample.sample_name, child.outputs["bam"], child.outputs["bai"])

    tumor_bam = process(tumor, "tumor_redux")
    normal_bam = process(normal, "normal_redux")
    depth = task.task(cobalt(
        tumor=tumor_bam,
        normal=normal_bam,
        reference=cobalt_reference,
        resources=resources["cobalt"],
        image=images.get("cobalt"),
    ))
    task.retain("read_depth_ratios", source=depth.outputs["read_depth_ratios"])
    if amber_loci is not None:
        frequencies = task.task(amber(
            tumor=tumor_bam,
            normal=normal_bam,
            reference=AmberReference(redux_reference.fasta, redux_reference.fai,
                                     amber_loci, redux_reference.genome_version),
            resources=resources["amber"],
            image=images.get("amber"),
        ))
        task.retain("b_allele_frequencies", source=frequencies.outputs["b_allele_frequencies"])
        if purple_reference is not None:
            fit = task.task(purple(
                tumor=tumor.sample_name,
                normal=normal.sample_name,
                amber=frequencies.outputs,
                cobalt=depth.outputs,
                fasta=redux_reference.fasta,
                fai=redux_reference.fai,
                sequence_dict=redux_reference.sequence_dict,
                gc_profile=cobalt_reference.gc_profile,
                reference=purple_reference,
                resources=resources["purple"],
                image=images.get("purple"),
            ))
            for name, output in fit.outputs.items():
                task.retain(name, source=output)
    return task
