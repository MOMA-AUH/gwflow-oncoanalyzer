import tomllib
from collections.abc import Mapping
from dataclasses import dataclass, fields
from importlib.metadata import version
from pathlib import Path

from gwflow import CompositeTask, task_template
from gwflow_genomics import BamSample, CramSample
from gwflow_hmftools_amber import AmberReference, amber
from gwflow_hmftools_bamtools import BamToolsReference, bamtools
from gwflow_hmftools_chord import chord
from gwflow_hmftools_cobalt import CobaltReference, cobalt
from gwflow_hmftools_cuppa import cuppa
from gwflow_hmftools_esvee import EsveeAnnotations, EsveeReference, esvee
from gwflow_hmftools_linx import LinxReference, linx, linx_germline, linx_visualize
from gwflow_hmftools_orange import orange
from gwflow_hmftools_peach import peach
from gwflow_hmftools_lilac import lilac
from gwflow_hmftools_virusbreakend import virusbreakend
from gwflow_hmftools_virusinterpreter import virusinterpreter
from gwflow_hmftools_pave import PaveAnnotations, PaveReference, pave
from gwflow_hmftools_purple import PurpleReference, PurpleVariants, purple
from gwflow_hmftools_qsee import qsee
from gwflow_hmftools_redux import ReduxReference, redux
from gwflow_hmftools_sage import SageReference, sage
from gwflow_hmftools_sigs import sigs


@dataclass(frozen=True)
class SagePanel:
    """GRCh38 confidence intervals and hotspot VCFs. Omit panel to use the shared driver TSV."""

    # Keep the optional BED first for existing four-argument callers.
    panel: str | Path | None = None
    high_confidence: str | Path | None = None
    somatic_hotspots: str | Path | None = None
    germline_hotspots: str | Path | None = None

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if field.name == "panel" and value is None:
                continue
            if not isinstance(value, (str, Path)) or not Path(value).name.strip():
                raise ValueError(f"{field.name} requires a file path")


@dataclass(frozen=True)
class LinxAnnotations:
    """Additional HMF Ensembl cache tables and the known fusions CSV for LINX."""

    protein_features: str | Path
    trans_splice_data: str | Path
    known_fusions: str | Path


_DNA_TOOLS = ("peach", "lilac", "virusbreakend", "virusinterpreter")


@dataclass(frozen=True)
class DnaReportingReference:
    """HMF misc directory and matching GRIDSS index directory for the supplied FASTA."""

    misc: str | Path
    gridss_index: str | Path

    def files(self, fasta):
        root = Path(self.misc)
        db = root / "virusbreakend"
        database = {p.relative_to(db).as_posix(): p for p in sorted(db.rglob("*")) if p.is_file()}
        index = {suffix: Path(self.gridss_index) / f"{Path(fasta).name}.{suffix}"
                 for suffix in ("amb", "ann", "bwt", "pac", "sa", "gridsscache", "img")}
        hla = {name: root / "lilac" / name for name in (
            "hla.38.bed", "hla_ref_aminoacid_sequences.csv", "hla_ref_nucleotide_sequences.csv",
            "lilac_allele_frequencies.csv")}
        files = {
            "haplotypes": root / "peach/haplotypes.38.tsv",
            "functions": root / "peach/haplotype_functions.38.tsv",
            "drugs": root / "peach/peach_drugs.38.tsv",
            "taxonomy": root / "virusinterpreter/taxonomy_db.tsv",
            "reporting": root / "virusinterpreter/virus_reporting_db.tsv",
            "blacklist": root / "virusinterpreter/virus_blacklisting_db.tsv",
        }
        if not database:
            raise ValueError(f"No VIRUSBreakend database files in {db}")
        return files, hla, index, database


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


def _pipeline_version():
    # A source checkout may be on a different revision than the installed package.
    source = Path(__file__).resolve().parents[1]
    if source.name == "src" and (source.parent / "pyproject.toml").is_file():
        return tomllib.loads((source.parent / "pyproject.toml").read_text())["project"]["version"]
    return version("gwflow-oncoanalyzer")


@task_template
def oncoanalyzer(
    *,
    tumor: CramSample,
    normal: CramSample,
    redux_reference: ReduxReference,
    cobalt_reference: CobaltReference,
    amber_loci: str | Path,
    purple_reference: PurpleReference,
    sage_panel: SagePanel,
    sage_pon: str | Path,
    driver_panel: str | Path,
    linx_annotations: LinxAnnotations,
    qsee_cohort_percentiles: str | Path,
    msi_jitter_sites: str | Path,
    pave_annotations: PaveAnnotations,
    esvee_annotations: EsveeAnnotations,
    signatures: str | Path,
    cuppa_classifier: str | Path,
    resources: Mapping[str, Mapping],
    dna_reporting: DnaReportingReference | None = None,
    primary_tumor_location: str | None = None,
    bwa_image: str | Path | None = None,
    images: Mapping[str, str | Path] | None = None,
) -> CompositeTask:
    """Analyze paired genomes, assess quality, and report DNA interpretations.

    Use a trusted GRCh38 CUPPA classifier. Deserializing a pickle can execute code.
    """
    if not isinstance(tumor, CramSample) or not isinstance(normal, CramSample):
        raise TypeError("tumor and normal must each be a CramSample")
    if not isinstance(redux_reference, ReduxReference) or not isinstance(cobalt_reference, CobaltReference):
        raise TypeError("Expected a ReduxReference and a CobaltReference")
    if not isinstance(amber_loci, (str, Path)) or not Path(amber_loci).name:
        raise ValueError("amber_loci must be a VCF file path")
    if not isinstance(purple_reference, PurpleReference):
        raise TypeError("purple_reference must be a PurpleReference")
    if not isinstance(sage_panel, SagePanel):
        raise TypeError("sage_panel must be a SagePanel")
    if not isinstance(sage_pon, (str, Path)) or not Path(sage_pon).name:
        raise ValueError("sage_pon must be the somatic panel of normals file")
    if not isinstance(driver_panel, (str, Path)) or not Path(driver_panel).name:
        raise ValueError("driver_panel must be a driver gene TSV path")
    if not isinstance(qsee_cohort_percentiles, (str, Path)) or not Path(qsee_cohort_percentiles).name:
        raise ValueError("qsee_cohort_percentiles must be a cohort percentiles file path")
    if not isinstance(linx_annotations, LinxAnnotations):
        raise TypeError("linx_annotations must be LinxAnnotations")
    if bwa_image is not None and (not isinstance(bwa_image, (str, Path)) or not Path(bwa_image).name):
        raise ValueError("bwa_image must be a BWA-MEM reference index image path")
    for key, path in (("msi_jitter_sites", msi_jitter_sites), ("signatures", signatures),
                      ("cuppa_classifier", cuppa_classifier)):
        if not isinstance(path, (str, Path)) or not Path(path).name:
            raise ValueError(f"{key} must be a file path")
    if not isinstance(pave_annotations, PaveAnnotations):
        raise TypeError("pave_annotations must be PaveAnnotations")
    if not isinstance(esvee_annotations, EsveeAnnotations):
        raise TypeError("esvee_annotations must be EsveeAnnotations")
    analyses = ("cobalt", "amber", "purple", "sage_somatic", "sage_germline",
                "pave_somatic", "pave_germline", "esvee", "linx", "linx_germline", "linx_visualize",
                "tumor_bamtools", "normal_bamtools", "qsee", "chord", "sigs", "cuppa", "orange")
    extra_files = []
    if dna_reporting is not None:
        if not isinstance(dna_reporting, DnaReportingReference):
            raise TypeError("dna_reporting must be DnaReportingReference")
        files, hla, index, database = dna_reporting.files(redux_reference.fasta)
        extra_files = [*files.values(), *hla.values(), *index.values(), *database.values()]
        analyses += _DNA_TOOLS
    _check_keys("resources", resources, ("tumor_redux", "normal_redux", *analyses), required=True)
    if images is None:
        images = {}
    tools = ("redux", "cobalt", "amber", "purple", "sage", "pave", "esvee", "linx", "bamtools", "qsee", "chord", "sigs", "cuppa", "orange")
    if dna_reporting is not None:
        tools += _DNA_TOOLS
        for name in _DNA_TOOLS:
            if name not in images:
                raise ValueError(f"Provide an absolute SIF path in images[{name!r}]")
    _check_keys("images", images, tools, required=False)
    for tool, path in images.items():
        if not isinstance(path, (str, Path)) or not Path(path).is_absolute():
            raise ValueError(f"images[{tool!r}] must be an absolute SIF path")

    task = CompositeTask(inputs=[
        *extra_files,
        tumor.cram, tumor.crai, normal.cram, normal.crai,
        redux_reference.fasta, redux_reference.fai, redux_reference.sequence_dict,
        cobalt_reference.gc_profile, amber_loci,
        *([sage_panel.panel] if sage_panel.panel is not None else []), sage_panel.high_confidence,
        sage_panel.somatic_hotspots, sage_panel.germline_hotspots, sage_pon, driver_panel,
        purple_reference.gene_data, purple_reference.trans_exon_data,
        linx_annotations.protein_features, linx_annotations.trans_splice_data,
        linx_annotations.known_fusions, qsee_cohort_percentiles,
        msi_jitter_sites, signatures, cuppa_classifier,
        pave_annotations.clinvar, pave_annotations.mappability,
        *(pave_annotations.gnomad if isinstance(pave_annotations.gnomad, tuple) else (pave_annotations.gnomad,)),
        pave_annotations.blocklist_regions, pave_annotations.blocklist_sites,
        esvee_annotations.pon_breakends, esvee_annotations.pon_breakpoints, esvee_annotations.known_hotspots,
        esvee_annotations.repeat_mask, esvee_annotations.unmap_regions,
        *([esvee_annotations.decoy_image] if esvee_annotations.decoy_image is not None else []),
        *([bwa_image] if bwa_image is not None else []),
    ])

    def process(sample, alias):
        child = task.task(
            redux(sample=sample, reference=redux_reference, msi_jitter_sites=msi_jitter_sites,
                  resources=resources[alias],
                  image=images.get("redux")),
            alias=alias,
        )
        bam = BamSample(sample.sample_name, child.outputs["bam"], child.outputs["bai"])
        for key in ("bqr", "jitter_params", "ms_table"):
            task.retain(f"{alias}_{key}", source=child.outputs[key])
        return bam, child.outputs

    tumor_bam, tumor_redux = process(tumor, "tumor_redux")
    normal_bam, normal_redux = process(normal, "normal_redux")
    duplicate_frequency = tumor_redux["duplicate_frequency"]
    task.retain("tumor_redux_duplicate_frequency", source=duplicate_frequency)
    metrics_reference = BamToolsReference(
        redux_reference.fasta, redux_reference.fai, redux_reference.sequence_dict,
        purple_reference.gene_data, purple_reference.trans_exon_data, driver_panel,
    )
    alignment_metrics = {}
    for alias, sample in (("tumor_bamtools", tumor_bam), ("normal_bamtools", normal_bam)):
        metrics = task.task(bamtools(
            sample=sample, reference=metrics_reference,
            resources=resources[alias], image=images.get("bamtools"),
        ), alias=alias)
        alignment_metrics[alias] = metrics.outputs
        for key, output in metrics.outputs.items():
            task.retain(f"{alias}_{key}", source=output)

    depth = task.task(cobalt(
        tumor=tumor_bam,
        normal=normal_bam,
        reference=cobalt_reference,
        resources=resources["cobalt"],
        image=images.get("cobalt"),
    ))
    for key in ("read_depth_ratios", "tumor_gc_medians", "normal_gc_medians"):
        task.retain(key, source=depth.outputs[key])

    frequencies = task.task(amber(
        tumor=tumor_bam,
        normal=normal_bam,
        reference=AmberReference(redux_reference.fasta, redux_reference.fai,
                                 amber_loci, redux_reference.genome_version),
        resources=resources["amber"],
        image=images.get("amber"),
    ))
    task.retain("b_allele_frequencies", source=frequencies.outputs["b_allele_frequencies"])

    pave_reference = PaveReference(
        redux_reference.fasta, redux_reference.fai, redux_reference.sequence_dict,
        purple_reference.gene_data, purple_reference.trans_exon_data,
    )
    annotated = {}
    if sage_panel.panel is None:
        panel_inputs = dict(driver_panel=driver_panel, gene_data=purple_reference.gene_data,
                            trans_exon_data=purple_reference.trans_exon_data)
    else:
        panel_inputs = dict(panel=sage_panel.panel)
    for mode, hotspots in (("somatic", sage_panel.somatic_hotspots),
                           ("germline", sage_panel.germline_hotspots)):
        alias = f"sage_{mode}"
        calls = task.task(sage(
            tumor=tumor_bam, normal=normal_bam, mode=mode,
            tumor_redux=tumor_redux, normal_redux=normal_redux,
            reference=SageReference(redux_reference.fasta, redux_reference.fai,
                                    redux_reference.sequence_dict, high_confidence=sage_panel.high_confidence,
                                    hotspots=hotspots, **panel_inputs),
            resources=resources[alias], image=images.get("sage"),
        ), alias=alias)
        for name, output in calls.outputs.items():
            task.retain(f"{alias}_{name}", source=output)

        annotation = task.task(pave(
            sample=tumor.sample_name, mode=mode, calls=calls.outputs, reference=pave_reference,
            annotations=pave_annotations,
            pon=sage_pon if mode == "somatic" else None,
            resources=resources[f"pave_{mode}"], image=images.get("pave"),
        ), alias=f"pave_{mode}")
        annotated[mode] = annotation.outputs
        for name, output in annotation.outputs.items():
            task.retain(f"pave_{mode}_{name}", source=output)

    structural = task.task(esvee(
        tumor=tumor_bam, normal=normal_bam,
        annotations=esvee_annotations,
        reference=EsveeReference(redux_reference.fasta, redux_reference.fai,
                                 redux_reference.sequence_dict, bwa_image),
        resources=resources["esvee"], image=images.get("esvee"),
    ))
    for name, output in structural.outputs.items():
        task.retain(f"esvee_{name}", source=output)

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
        variants=PurpleVariants(
            somatic=annotated["somatic"], germline=annotated["germline"],
            structural=structural.outputs, driver_panel=driver_panel,
            somatic_hotspots=sage_panel.somatic_hotspots,
            germline_hotspots=sage_panel.germline_hotspots,
        ),
        resources=resources["purple"],
        image=images.get("purple"),
    ))
    for name, output in fit.outputs.items():
        task.retain(name, source=output)

    annotations = LinxReference(
        gene_data=purple_reference.gene_data,
        trans_exon_data=purple_reference.trans_exon_data,
        protein_features=linx_annotations.protein_features,
        trans_splice_data=linx_annotations.trans_splice_data,
        driver_panel=driver_panel,
        known_fusions=linx_annotations.known_fusions,
    )
    interpretations = {}
    for name, annotate in (("linx", linx), ("linx_germline", linx_germline)):
        interpretation = task.task(annotate(
            tumor=tumor.sample_name,
            purple=fit.outputs,
            reference=annotations,
            resources=resources[name],
            image=images.get("linx"),
        ))
        interpretations[name] = interpretation.outputs
        for key, output in interpretation.outputs.items():
            task.retain(f"{name}_{key}", source=output)

    plots = task.task(linx_visualize(
        tumor=tumor.sample_name,
        annotations=interpretations["linx"], reference=annotations,
        amber=frequencies.outputs, cobalt=depth.outputs, purple=fit.outputs,
        resources=resources["linx_visualize"], image=images.get("linx"),
    ))
    task.retain("linx_reportable_plots", source=plots.outputs["reportable_plots"])

    quality = task.task(qsee(
        tumor=tumor.sample_name,
        normal=normal.sample_name,
        tumor_bamtools=alignment_metrics["tumor_bamtools"],
        normal_bamtools=alignment_metrics["normal_bamtools"],
        tumor_redux=tumor_redux, normal_redux=normal_redux,
        tumor_duplicate_frequency=duplicate_frequency,
        cobalt=depth.outputs,
        esvee=structural.outputs,
        purple=fit.outputs,
        driver_panel=driver_panel,
        cohort_percentiles=qsee_cohort_percentiles,
        resources=resources["qsee"],
        image=images.get("qsee"),
    ))
    for key, output in quality.outputs.items():
        task.retain(f"qsee_{key}", source=output)

    hrd = task.task(chord(
        tumor=tumor.sample_name, purple=fit.outputs,
        fasta=redux_reference.fasta, fai=redux_reference.fai,
        sequence_dict=redux_reference.sequence_dict,
        resources=resources["chord"], image=images.get("chord"),
    ))
    allocations = task.task(sigs(
        tumor=tumor.sample_name, purple=fit.outputs, signatures=signatures,
        resources=resources["sigs"], image=images.get("sigs"),
    ))
    report_inputs = dict(primary_tumor_location=primary_tumor_location)
    viral_inputs = {}
    if dna_reporting is not None:
        genome = dict(fasta=redux_reference.fasta, fai=redux_reference.fai,
                      sequence_dict=redux_reference.sequence_dict)
        calls = task.task(virusbreakend(
            tumor=tumor_bam, **genome, index=index, database=database,
            resources=resources["virusbreakend"], image=images["virusbreakend"],
        ))
        viruses = task.task(virusinterpreter(
            tumor=tumor.sample_name, summary=calls.outputs["summary"], purple=fit.outputs,
            metrics=alignment_metrics["tumor_bamtools"], taxonomy=files["taxonomy"],
            reporting=files["reporting"], blacklist=files["blacklist"],
            resources=resources["virusinterpreter"], image=images["virusinterpreter"],
        ))
        genotypes = task.task(peach(
            normal=normal.sample_name, germline_vcf=fit.outputs["germline_vcf"],
            haplotypes=files["haplotypes"], functions=files["functions"], drugs=files["drugs"],
            resources=resources["peach"], image=images["peach"],
        ))
        typing = task.task(lilac(
            tumor=tumor_bam, normal=normal_bam, **genome, purple=fit.outputs, reference_files=hla,
            resources=resources["lilac"], image=images["lilac"],
        ))
        for name, child in (("peach", genotypes), ("lilac", typing),
                            ("virusbreakend", calls), ("virusinterpreter", viruses)):
            for key, output in child.outputs.items():
                task.retain(f"{name}_{key}", source=output)
        viral_inputs = dict(virus_annotation=viruses.outputs["annotated"])
        report_inputs.update(peach_genotypes=genotypes.outputs["best"], lilac=typing.outputs)

    prediction = task.task(cuppa(
        **viral_inputs,
        tumor=tumor.sample_name, purple=fit.outputs, linx=interpretations["linx"],
        classifier=cuppa_classifier, resources=resources["cuppa"], image=images.get("cuppa"),
    ))
    for tool, child in (("chord", hrd), ("sigs", allocations), ("cuppa", prediction)):
        for key, output in child.outputs.items():
            task.retain(f"{tool}_{key}", source=output)

    report = task.task(orange(
        **report_inputs, **viral_inputs,
        tumor=tumor.sample_name,
        normal=normal.sample_name,
        chord_prediction=hrd.outputs["prediction"],
        sig_allocation=allocations.outputs["allocation"],
        cuppa=prediction.outputs,
        pipeline_version=_pipeline_version(),
        purple=fit.outputs,
        linx=interpretations["linx"],
        linx_germline=interpretations["linx_germline"],
        linx_reportable_plots=plots.outputs["reportable_plots"],
        qsee_report_png=quality.outputs["report_png"],
        resources=resources["orange"],
        image=images.get("orange"),
    ))
    for key, output in report.outputs.items():
        task.retain(f"orange_{key}", source=output)
    return task
