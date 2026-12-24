from collections.abc import Mapping
from pathlib import Path

from gwflow import CompositeTask, task_template
from gwflow_genomics import BamSample, CramSample
from gwflow_hmftools_cobalt import CobaltReference, cobalt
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
    images: Mapping[str, str | Path] | None = None,
) -> CompositeTask:
    """Connect two independent REDUX jobs to paired COBALT for one analysis group."""
    if not isinstance(tumor, CramSample) or not isinstance(normal, CramSample):
        raise TypeError("tumor and normal must each be a CramSample")
    if not isinstance(redux_reference, ReduxReference) or not isinstance(cobalt_reference, CobaltReference):
        raise TypeError("Expected a ReduxReference and a CobaltReference")
    _check_keys("resources", resources, ("tumor_redux", "normal_redux", "cobalt"), required=True)
    if images is None:
        images = {}
    _check_keys("images", images, ("redux", "cobalt"), required=False)
    for tool, path in images.items():
        if not isinstance(path, (str, Path)) or not Path(path).is_absolute():
            raise ValueError(f"images[{tool!r}] must be an absolute SIF path")

    task = CompositeTask(inputs=[
        tumor.cram, tumor.crai, normal.cram, normal.crai,
        redux_reference.fasta, redux_reference.fai, redux_reference.sequence_dict,
        cobalt_reference.gc_profile,
    ])

    def process(sample, alias):
        child = task.task(
            redux(sample=sample, reference=redux_reference, resources=resources[alias],
                  image=images.get("redux")),
            alias=alias,
        )
        return BamSample(sample.sample_name, child.outputs["bam"], child.outputs["bai"])

    paired = task.task(cobalt(
        tumor=process(tumor, "tumor_redux"),
        normal=process(normal, "normal_redux"),
        reference=cobalt_reference,
        resources=resources["cobalt"],
        image=images.get("cobalt"),
    ))
    task.retain("read_depth_ratios", source=paired.outputs["read_depth_ratios"])
    return task
