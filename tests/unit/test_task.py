import gzip
import runpy
import shlex
import tempfile
import tomllib
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import gwflow_genomics
import gwflow_hmftools_amber
import gwflow_hmftools_bamtools
import gwflow_hmftools_cobalt
import gwflow_hmftools_orange
import gwflow_hmftools_purple
import gwflow_hmftools_qsee
import gwflow_hmftools_redux
from gwflow import CompositeTask, Task, Workflow, task_template
from gwflow_oncoanalyzer import (
    CobaltReference, CramSample, EsveeAnnotations, LinxAnnotations, PaveAnnotations, PurpleReference,
    ReduxReference, SagePanel, oncoanalyzer,
)

ROOT = Path(__file__).resolve().parents[2]
IMAGES = {"redux": Path("/shared/redux.sif"), "cobalt": "/shared/cobalt.sif",
          "amber": "/shared/amber.sif", "purple": "/shared/purple.sif", "sage": "/shared/sage.sif", "pave": "/shared/pave.sif",
          "esvee": "/shared/esvee.sif", "linx": "/shared/linx.sif", "bamtools": "/shared/bamtools.sif",
          "chord": "/shared/chord.sif", "sigs": "/shared/sigs.sif", "cuppa": "/shared/cuppa.sif",
          "qsee": "/shared/qsee.sif", "orange": "/shared/orange.sif"}
BUDGET = {"cores": 2, "memory": "4g", "walltime": "00:30:00"}
JOBS = ("tumor_redux", "normal_redux", "cobalt", "amber", "purple", "sage_somatic", "sage_germline", "pave_somatic", "pave_germline", "esvee", "linx", "linx_germline", "linx_visualize",
        "tumor_bamtools", "normal_bamtools", "qsee", "chord", "sigs", "cuppa", "orange")
OUTPUTS = {"read_depth_ratios", "b_allele_frequencies", "purity", "somatic_copy_numbers",
           "gene_copy_numbers", "purple_qc"}
CALLS = {f"{tool}_{mode}_{kind}" for tool in ("sage", "pave") for mode in ("somatic", "germline") for kind in ("vcf", "tbi")}
OUTPUTS.update(CALLS)
METRICS = {f"{role}_bamtools_{key}": (f"{role}_bamtools", key)
           for role in ("tumor", "normal")
           for key in ("summary", "coverage", "flag_counts", "frag_length", "partition_stats",
                       "gene_coverage", "exon_coverage")}
OUTPUTS.update(METRICS)
QUALITY_TABLES = {
    "tumor_redux_duplicate_frequency": ("tumor_redux", "duplicate_frequency"),
    "tumor_gc_medians": ("cobalt", "tumor_gc_medians"),
    "normal_gc_medians": ("cobalt", "normal_gc_medians"),
    "esvee_discordant_stats": ("esvee", "discordant_stats"),
}
OUTPUTS.update(QUALITY_TABLES)
QSEE = {"qsee_status", "qsee_vis_data", "qsee_report_pdf", "qsee_report_png"}
OUTPUTS.update(QSEE)
ORANGE = {"orange_pdf", "orange_json", "orange_bundle"}
INTERPRETATION = {"chord_prediction", "chord_mutation_contexts", "sigs_allocation", "sigs_snv_counts",
                  "cuppa_features", "cuppa_predictions", "cuppa_vis_data", "cuppa_plot"}
OUTPUTS.update(INTERPRETATION)
CALIBRATION = {f"{role}_redux_{key}": (f"{role}_redux", key)
               for role in ("tumor", "normal") for key in ("bqr", "jitter_params", "ms_table")}
OUTPUTS.update(CALIBRATION)
OUTPUTS.update(ORANGE)
STRUCTURAL = {f"esvee_{mode}_{kind}" for mode in ("somatic", "germline", "unfiltered")
              for kind in ("vcf", "tbi")}
OUTPUTS.update(STRUCTURAL)
REPORTS = {"linx_svs", "linx_clusters", "linx_links", "linx_breakends", "linx_fusions",
           "linx_drivers", "linx_driver_catalog"}
GERMLINE_REPORTS = {"linx_germline_svs", "linx_germline_clusters", "linx_germline_links",
                    "linx_germline_breakends", "linx_germline_disruptions", "linx_germline_driver_catalog"}
REPORTS.update({"linx_vis_sv_data", "linx_vis_gene_exon", "linx_vis_segments", "linx_vis_fusion",
                "linx_vis_protein_domain", "linx_vis_copy_number"})
OUTPUTS.update(REPORTS | GERMLINE_REPORTS | {"purple_segments", "linx_reportable_plots"})
OUTPUTS.update({"chromosome_arm_copy_numbers", "germline_amp_del", "plot_circos", "plot_input",
                "plot_copy_number", "plot_minor_allele", "plot_purity_range", "plot_clonality",
                "plot_rainfall", "plot_variant_copy_number"})
OUTPUTS.update({"somatic_drivers", "germline_drivers"})
OUTPUTS.update(f"{kind}_{ext}" for kind in ("somatic", "germline", "somatic_sv", "germline_sv")
               for ext in ("vcf", "tbi"))
RESOURCES = {name: dict(BUDGET, cores=i) for i, name in enumerate(JOBS, start=1)}


def arguments():
    return dict(
        tumor=CramSample("Case-T", "T.cram", "T.crai"),
        normal=CramSample("Case-N", "N.cram", "N.crai"),
        redux_reference=ReduxReference("ref.fa", "ref.fai", "ref.dict", 38),
        cobalt_reference=CobaltReference("profile.cnp", 38),
        amber_loci=Path("sites.vcf"),
        purple_reference=PurpleReference("cache/genes.csv", "cache/transcripts.csv"),
        sage_panel=SagePanel(high_confidence="high.bed", somatic_hotspots="somatic.vcf",
                             germline_hotspots="germline.vcf"),
        msi_jitter_sites="data/sites.tsv.gz",
        signatures="signatures.csv",
        cuppa_classifier="test-classifier.pickle.gz",
        pave_annotations=PaveAnnotations(
            "data/clinvar.vcf", "data/map.bed", "data/gnomad.csv", "data/block.bed", "data/block.vcf",
        ),
        esvee_annotations=EsveeAnnotations(
            "data/pon.bed", "data/pon.bedpe", "data/hotspots.bedpe", "data/repeats.fa", "data/unmap.tsv",
        ),
        sage_pon="pon.tsv",
        driver_panel="drivers.tsv",
        qsee_cohort_percentiles=Path("cohort.tsv.gz"),
        linx_annotations=LinxAnnotations("proteins.csv", "splice.csv", "fusions.csv"),
        resources=RESOURCES,
        images=IMAGES,
    )


def build(**changes):
    return oncoanalyzer(**(arguments() | changes))


def variant_targets(**changes):
    # Inspect the real Tasks passed to gwflow at registration.
    with patch.object(CompositeTask, "task", autospec=True, side_effect=CompositeTask.task) as register:
        pair = build(**changes)
    return pair, {call.kwargs["alias"]: call.args[1].targets["process"]
                  for call in register.call_args_list
                  if call.kwargs.get("alias", "").startswith(("sage_", "pave_"))}


@task_template
def mapping():
    task = Task(inputs=[])
    target = task.target("map", inputs=[], outputs=["out.cram", "out.crai"])
    target << "touch out.cram out.crai"
    for key in ("cram", "crai"):
        task.retain(key, source=target.output("out." + key), path="out." + key)
    return task


class CompositeTests(unittest.TestCase):
    def test_sage_shares_driver_inputs_and_passes_both_indexed_calls_to_pave(self):
        pair, targets = variant_targets()
        self.assertNotIn("panel.bed", pair.inputs)
        for mode, first, second in (("somatic", "Case-T", "Case-N"), ("germline", "Case-N", "Case-T")):
            target = targets[f"sage_{mode}"]
            staged = target.stage_as
            files = {key: value for key, value in staged.items() if isinstance(value, (str, Path))}
            self.assertEqual(files, {
                "reference.fa": "ref.fa", "reference.fa.fai": "ref.fai", "reference.dict": "ref.dict",
                "hotspots.vcf": f"{mode}.vcf", "high_confidence.bed": "high.bed",
                "DriverGenePanel.38.tsv": "drivers.tsv",
                "ensembl_data/ensembl_gene_data.csv": "cache/genes.csv",
                "ensembl_data/ensembl_trans_exon_data.csv": "cache/transcripts.csv",
            })
            self.assertCountEqual(target.inputs, staged.values())
            for role, sample in (("tumor", "Case-T"), ("normal", "Case-N")):
                for key, suffix in (("bqr", "tsv"), ("jitter_params", "tsv"), ("ms_table", "tsv.gz")):
                    table = staged[f"redux/{sample}.redux.{key}.{suffix}"]
                    self.assertEqual((table.task_name, table.name), (f"{role}_redux", key))
            cmd = shlex.split(target.spec)
            for flag, value in (("-tumor", first), ("-reference", second), ("-jitter_bqr_dir", "redux/"),
                                ("-driver_gene_panel", "DriverGenePanel.38.tsv"),
                                ("-ensembl_data_dir", "ensembl_data"), ("-hotspots", "hotspots.vcf"),
                                ("-high_confidence_bed", "high_confidence.bed")):
                self.assertEqual(cmd[cmd.index(flag) + 1], value)
            self.assertNotIn("-panel_bed", cmd)
            self.assertEqual("-germline" in cmd, mode == "germline")
            self.assertEqual("-panel_only" in cmd, mode == "germline")
            pave = targets[f"pave_{mode}"]
            for key, path in (("vcf", "calls.vcf.gz"), ("tbi", "calls.vcf.gz.tbi")):
                call = pave.stage_as[path]
                self.assertEqual((call.task_name, call.name), (f"sage_{mode}", key))

    def test_sage_explicit_bed_preserves_legacy_calls(self):
        pair, targets = variant_targets(sage_panel=SagePanel("legacy.bed", "high.bed", "s.vcf", "g.vcf"))
        self.assertIn("legacy.bed", pair.inputs)
        self.assertIn("drivers.tsv", pair.inputs)
        for mode in ("somatic", "germline"):
            target = targets[f"sage_{mode}"]
            self.assertEqual(target.stage_as["panel.bed"], "legacy.bed")
            self.assertIn("legacy.bed", target.inputs)
            self.assertTrue({"drivers.tsv", "cache/genes.csv", "cache/transcripts.csv"}.isdisjoint(target.inputs))
            self.assertIn("-panel_bed panel.bed", target.spec)
            self.assertNotIn("-driver_gene_panel", target.spec)
            self.assertNotIn("-ensembl_data_dir", target.spec)

    def test_sage_requires_high_confidence_and_both_hotspots(self):
        files = dict(high_confidence="high.bed", somatic_hotspots="s.vcf", germline_hotspots="g.vcf")
        for field in files:
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, field):
                SagePanel(**(files | {field: None}))
        for field in ("panel", *files):
            for value in ("", " ", Path("."), 42):
                with self.subTest(field=field, value=value), self.assertRaisesRegex(ValueError, field):
                    SagePanel(**(files | {field: value}))

    def test_all_reference_arguments_are_required(self):
        for name in ("redux_reference", "cobalt_reference", "amber_loci", "purple_reference", "sage_panel", "sage_pon", "driver_panel", "linx_annotations", "qsee_cohort_percentiles",
                     "signatures", "msi_jitter_sites", "pave_annotations", "esvee_annotations", "cuppa_classifier"):
            args = arguments()
            del args[name]
            with self.subTest(name=name), self.assertRaisesRegex(TypeError, name):
                oncoanalyzer(**args)

    def test_partial_workflows_cannot_skip_stages(self):
        for omitted in (("amber_loci", "purple_reference"), ("purple_reference",)):
            args = arguments()
            for name in omitted:
                del args[name]
            skipped = {name.split("_")[0] for name in omitted}
            args["resources"] = {job: budget for job, budget in RESOURCES.items() if job not in skipped}
            args["images"] = {tool: path for tool, path in IMAGES.items() if tool not in skipped}
            with self.subTest(omitted=omitted), self.assertRaisesRegex(TypeError, "purple_reference"):
                oncoanalyzer(**args)

    def test_invalid_profiling_inputs(self):
        for loci in (None, "", Path("."), 42):
            with self.subTest(loci=loci), self.assertRaisesRegex(ValueError, "amber_loci"):
                build(amber_loci=loci)
        for reference in (None, "cache"):
            with self.subTest(reference=reference), self.assertRaisesRegex(TypeError, "PurpleReference"):
                build(purple_reference=reference)
        with self.assertRaisesRegex(ValueError, "gene_data"):
            PurpleReference("", "exons.csv")
        with self.assertRaisesRegex(ValueError, "trans_exon_data"):
            PurpleReference("genes.csv", None)

    def test_amber_shares_redux_alignments_and_reference_with_existing_tasks(self):
        with patch("gwflow_oncoanalyzer.task.redux", wraps=gwflow_hmftools_redux.redux) as redux, \
             patch("gwflow_oncoanalyzer.task.cobalt", wraps=gwflow_hmftools_cobalt.cobalt) as cobalt, \
             patch("gwflow_oncoanalyzer.task.amber", wraps=gwflow_hmftools_amber.amber) as amber:
            pair = build(amber_loci="sites.vcf.gz")
        self.assertEqual(redux.call_count, 2)
        amber.assert_called_once()
        args = amber.call_args.kwargs
        for role in ("tumor", "normal"):
            self.assertIs(args[role], cobalt.call_args.kwargs[role])
        self.assertEqual(args["reference"], gwflow_hmftools_amber.AmberReference(
            "ref.fa", "ref.fai", "sites.vcf.gz", 38))
        self.assertEqual(args["resources"], RESOURCES["amber"])
        self.assertEqual(args["image"], IMAGES["amber"])
        self.assertIn("sites.vcf.gz", pair.inputs)

    def test_public_interface_and_repeated_registration(self):
        self.assertIs(CramSample, gwflow_genomics.CramSample)
        self.assertIs(ReduxReference, gwflow_hmftools_redux.ReduxReference)
        self.assertIs(CobaltReference, gwflow_hmftools_cobalt.CobaltReference)
        self.assertIs(PurpleReference, gwflow_hmftools_purple.PurpleReference)
        pair = build()
        self.assertIsInstance(pair, CompositeTask)
        self.assertCountEqual(pair.inputs, ["T.cram", "T.crai", "N.cram", "N.crai",
                                            "ref.fa", "ref.fai", "ref.dict", "profile.cnp",
                                            Path("sites.vcf"), "cache/genes.csv", "cache/transcripts.csv",
                                            "high.bed", "somatic.vcf", "germline.vcf", "pon.tsv", "drivers.tsv",
                                            "proteins.csv", "splice.csv", "fusions.csv", Path("cohort.tsv.gz"),
                                            "data/sites.tsv.gz", "signatures.csv", "test-classifier.pickle.gz",
                                            "data/map.bed", "data/gnomad.csv", "data/clinvar.vcf",
                                            "data/block.bed", "data/block.vcf", "data/pon.bed", "data/pon.bedpe",
                                            "data/hotspots.bedpe", "data/unmap.tsv", "data/repeats.fa"])
        self.assertEqual(set(pair.retained), OUTPUTS)
        owners = {"read_depth_ratios": "cobalt", "b_allele_frequencies": "amber"}
        for name, source in pair.retained.items():
            if name in ORANGE:
                self.assertEqual((source.task_name, source.name), ("orange", name.removeprefix("orange_")))
            elif name in INTERPRETATION:
                self.assertEqual((source.task_name, source.name), tuple(name.split("_", 1)))
            elif name in CALIBRATION:
                self.assertEqual((source.task_name, source.name), CALIBRATION[name])
            elif name in QSEE:
                self.assertEqual((source.task_name, source.name), ("qsee", name.removeprefix("qsee_")))
            elif name in QUALITY_TABLES:
                self.assertEqual((source.task_name, source.name), QUALITY_TABLES[name])
            elif name in METRICS:
                self.assertEqual((source.task_name, source.name), METRICS[name])
            elif name == "linx_reportable_plots":
                self.assertEqual((source.task_name, source.name), ("linx_visualize", "reportable_plots"))
            elif name in GERMLINE_REPORTS:
                self.assertEqual((source.task_name, source.name),
                                 ("linx_germline", name.removeprefix("linx_germline_")))
            elif name in REPORTS:
                self.assertEqual((source.task_name, source.name), ("linx", name.removeprefix("linx_")))
            elif name in STRUCTURAL:
                self.assertEqual((source.task_name, source.name), ("esvee", name.removeprefix("esvee_")))
            elif name in CALLS:
                self.assertEqual((source.task_name, source.name), tuple(name.rsplit("_", 1)))
            else:
                self.assertEqual((source.task_name, source.name), (owners.get(name, "purple"), name))
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            for key in ("group_A", "group_B"):
                registered = workflow.task(pair, key=key)
                self.assertEqual(set(registered.outputs), OUTPUTS)
                for output in registered.outputs.values():
                    self.assertEqual(output.task_name, f"oncoanalyzer__{key}")

    def test_child_connections_budgets_and_ownership(self):
        with patch("gwflow_oncoanalyzer.task.redux", wraps=gwflow_hmftools_redux.redux) as redux, \
             patch("gwflow_oncoanalyzer.task.cobalt", wraps=gwflow_hmftools_cobalt.cobalt) as cobalt:
            build()
        self.assertEqual(redux.call_count, 2)
        cobalt.assert_called_once()
        pair = cobalt.call_args.kwargs
        self.assertEqual(pair["resources"], RESOURCES["cobalt"])
        self.assertEqual(pair["image"], IMAGES["cobalt"])
        self.assertEqual(pair["reference"].gc_profile, "profile.cnp")
        for role, call in zip(("tumor", "normal"), redux.call_args_list):
            name = role + "_redux"
            self.assertEqual(call.kwargs["resources"], RESOURCES[name])
            self.assertEqual(call.kwargs["image"], IMAGES["redux"])
            self.assertEqual(call.kwargs["reference"].fasta, "ref.fa")
            self.assertEqual(pair[role].sample_name, call.kwargs["sample"].sample_name)
            for key in ("bam", "bai"):
                file = getattr(pair[role], key)
                self.assertEqual((file.task_name, file.name), (name, key))

    def test_each_metrics_task_uses_its_own_redux_output(self):
        with patch("gwflow_oncoanalyzer.task.bamtools", wraps=gwflow_hmftools_bamtools.bamtools) as metrics:
            build()
        self.assertEqual(metrics.call_count, 2)
        for role, call in zip(("tumor", "normal"), metrics.call_args_list, strict=True):
            args = call.kwargs
            self.assertEqual(args["sample"].sample_name, arguments()[role].sample_name)
            for key in ("bam", "bai"):
                output = getattr(args["sample"], key)
                self.assertEqual((output.task_name, output.name), (role + "_redux", key))
            self.assertEqual(args["reference"], gwflow_hmftools_bamtools.BamToolsReference(
                "ref.fa", "ref.fai", "ref.dict", "cache/genes.csv", "cache/transcripts.csv", "drivers.tsv"))
            self.assertEqual(args["resources"], RESOURCES[role + "_bamtools"])
            self.assertEqual(args["image"], IMAGES["bamtools"])

    def test_extended_reporting(self):
        from gwflow_oncoanalyzer import DnaReportingReference
        from gwflow_hmftools_cuppa import cuppa
        tools = ("peach", "lilac", "virusbreakend", "virusinterpreter")
        with tempfile.TemporaryDirectory() as root:
            for name in ("hash.k2d", "opts.k2d", "taxo.k2d", "seqid2taxid.map", "taxid10239.nbr",
                         "taxonomy/nodes.dmp", "library/viral/library.fna"):
                path = Path(root) / "virusbreakend" / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.touch()
            changes = dict(dna_reporting=DnaReportingReference(root, "index"),
                           primary_tumor_location="cancer", resources=RESOURCES | dict.fromkeys(tools, BUDGET),
                           images=IMAGES | {t: f"/{t}.sif" for t in tools})
            with patch("gwflow_oncoanalyzer.task.cuppa", wraps=cuppa) as predict, patch(
                    "gwflow_oncoanalyzer.task.orange", wraps=gwflow_hmftools_orange.orange) as report:
                pair = build(**changes)
            args = report.call_args.kwargs
            self.assertIs(args["virus_annotation"], predict.call_args.kwargs["virus_annotation"])
            self.assertEqual(args["virus_annotation"].task_name, "virusinterpreter")
            self.assertEqual(args["peach_genotypes"].name, "best")
            self.assertEqual(args["lilac"]["qc"].task_name, "lilac")
            self.assertEqual(args["primary_tumor_location"], "cancer")
            self.assertIn("virusbreakend_summary", pair.retained)
            self.assertIn(Path(root) / "virusbreakend/hash.k2d", pair.inputs)
            with ExitStack() as stack:
                defaults = [stack.enter_context(patch(f"gwflow_hmftools_{t}.task.resolve_image",
                                                      return_value=Path(f"/{t}.sif"))) for t in tools]
                build(**(changes | {"images": IMAGES}))
                for resolve in defaults:
                    resolve.assert_called_once_with(None)

    def test_quality_report_consumes_paired_task_outputs(self):
        with patch("gwflow_oncoanalyzer.task.qsee", wraps=gwflow_hmftools_qsee.qsee) as quality:
            build()
        quality.assert_called_once()
        args = quality.call_args.kwargs
        self.assertEqual((args["tumor"], args["normal"]), ("Case-T", "Case-N"))
        self.assertEqual(args["cohort_percentiles"], Path("cohort.tsv.gz"))
        self.assertEqual(args["driver_panel"], "drivers.tsv")
        self.assertEqual(args["resources"], RESOURCES["qsee"])
        self.assertEqual(args["image"], IMAGES["qsee"])
        for role in ("tumor_redux", "normal_redux"):
            for key in ("bqr", "ms_table"):
                table = args[role][key]
                self.assertEqual((table.task_name, table.name), (role, key))
        duplicate = args["tumor_duplicate_frequency"]
        self.assertEqual((duplicate.task_name, duplicate.name), ("tumor_redux", "duplicate_frequency"))
        for owner, keys in (
            ("tumor_bamtools", ("summary", "gene_coverage")),
            ("normal_bamtools", ("summary", "gene_coverage")),
            ("cobalt", ("tumor_gc_medians", "normal_gc_medians")),
            ("esvee", ("discordant_stats",)),
            ("purple", ("purity", "purple_qc")),
        ):
            for key in keys:
                output = args[owner][key]
                self.assertEqual((output.task_name, output.name), (owner, key))

    def test_invalid_interpretation_inputs(self):
        for key in ("msi_jitter_sites", "signatures", "cuppa_classifier"):
            for value in (None, "", Path(".")):
                with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, key):
                    build(**{key: value})
        for key in ("pave_annotations", "esvee_annotations"):
            with self.assertRaisesRegex(TypeError, key):
                build(**{key: None})

    def test_chromosome_files_and_decoy_are_individual_inputs(self):
        files = tuple(f"freq.{i}.csv.gz" for i in (*range(1, 23), "X", "Y"))
        pair = build(
            pave_annotations=PaveAnnotations("clinvar", "map", files, "bed", "sites"),
            esvee_annotations=EsveeAnnotations("sgl", "sv", "hot", "repeat", "unmap", "decoy.img"),
        )
        self.assertIn("decoy.img", pair.inputs)
        self.assertNotIn(files, pair.inputs)
        self.assertTrue(set(files) <= set(pair.inputs))

    def test_quality_report_requires_cohort_percentiles(self):
        for value in (None, "", Path(".")):
            with self.assertRaisesRegex(ValueError, "qsee_cohort_percentiles"):
                build(qsee_cohort_percentiles=value)

    def test_orange_report_uses_the_fit_both_interpretations_and_quality_plot(self):
        with patch("gwflow_oncoanalyzer.task.orange", wraps=gwflow_hmftools_orange.orange) as report:
            build()
        report.assert_called_once()
        args = report.call_args.kwargs
        self.assertEqual((args["tumor"], args["normal"]), ("Case-T", "Case-N"))
        version = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
        self.assertEqual(args["pipeline_version"], version)
        self.assertEqual(args["resources"], RESOURCES["orange"])
        self.assertEqual(args["image"], IMAGES["orange"])
        for owner, keys in (
            ("purple", ("purity", "purple_qc", "plot_circos", "somatic_vcf", "germline_vcf")),
            ("linx", ("fusions", "driver_catalog", "svs")),
            ("linx_germline", ("disruptions", "driver_catalog", "svs")),
        ):
            for key in keys:
                output = args[owner][key]
                self.assertEqual((output.task_name, output.name), (owner, key))
        for name, tool, key in (("chord_prediction", "chord", "prediction"),
                                ("sig_allocation", "sigs", "allocation")):
            self.assertEqual((args[name].task_name, args[name].name), (tool, key))
        for key in ("plot", "vis_data"):
            self.assertEqual((args["cuppa"][key].task_name, args["cuppa"][key].name), ("cuppa", key))
        plots = args["linx_reportable_plots"]
        self.assertEqual((plots.task_name, plots.name), ("linx_visualize", "reportable_plots"))
        quality = args["qsee_report_png"]
        self.assertEqual((quality.task_name, quality.name), ("qsee", "report_png"))

    def test_upstream_cram_and_index(self):
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            outputs = workflow.task(mapping()).outputs
            pair = build(tumor=CramSample("Case", outputs["cram"], outputs["crai"]))
            self.assertIs(pair.inputs[0], outputs["cram"])
            self.assertIs(pair.inputs[1], outputs["crai"])
            workflow.task(pair)

    def test_partial_and_default_images(self):
        # Emulate released manifests while keeping source builds unpublished.
        for images in (None, {}, *({tool: "/new.sif"} for tool in IMAGES)):
            with self.subTest(images=images), ExitStack() as stack:
                lookups = {
                    tool: stack.enter_context(patch(f"gwflow_hmftools_{tool}.task._image", return_value=path))
                    for tool, path in IMAGES.items()
                }
                build(images=images)
                for tool, lookup in lookups.items():
                    expected = (images or {}).get(tool)
                    self.assertEqual([call.args[0] for call in lookup.call_args_list],
                                     [expected] * ({"redux": 2, "sage": 2, "pave": 2, "linx": 3, "bamtools": 2}.get(tool, 1)))

    def test_somatic_filter_requires_panel_of_normals(self):
        for value in (None, "", Path(".")):
            with self.assertRaisesRegex(ValueError, "sage_pon"):
                build(sage_pon=value)

    def test_prebuilt_bwa_image_is_an_input(self):
        pair = build(bwa_image="ref.fa.img")
        self.assertIn("ref.fa.img", pair.inputs)
        with self.assertRaisesRegex(ValueError, "bwa_image"):
            build(bwa_image="")

    def test_driver_panel_is_required(self):
        for value in (None, "", Path(".")):
            with self.assertRaisesRegex(ValueError, "driver_panel"):
                build(driver_panel=value)

    def test_linx_requires_its_annotations(self):
        with self.assertRaisesRegex(TypeError, "LinxAnnotations"):
            build(linx_annotations=None)
        with self.assertRaisesRegex(ValueError, "known_fusions"):
            build(linx_annotations=LinxAnnotations("proteins.csv", "splice.csv", ""))

    def test_invalid_images(self):
        with self.assertRaisesRegex(TypeError, "images"):
            build(images=[])
        with self.assertRaisesRegex(ValueError, "images.*tumor_redux.*redux.*cobalt"):
            build(images={"tumor_redux": "/r.sif"})
        for value in (None, "r.sif", ""):
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(images={"redux": value})

    def test_invalid_resources(self):
        with self.assertRaisesRegex(TypeError, "resources"):
            build(resources=None)
        with self.assertRaisesRegex(ValueError, "resources.*extra.*tumor_redux.*normal_redux.*cobalt"):
            build(resources=dict(RESOURCES, extra=BUDGET))
        for job in JOBS:
            with self.assertRaisesRegex(ValueError, job):
                build(resources={k: v for k, v in RESOURCES.items() if k != job})
            with self.assertRaisesRegex(ValueError, "threads"):
                build(resources={**RESOURCES, job: dict(BUDGET, threads=2)})

    def test_bad_samples_and_references(self):
        with self.assertRaisesRegex(ValueError, "distinct"):
            build(normal=CramSample("Case-T", "N.cram", "N.crai"))
        for key in ("tumor", "normal", "redux_reference", "cobalt_reference"):
            with self.subTest(key=key), self.assertRaises(TypeError):
                build(**{key: None})


class ParentTests(unittest.TestCase):
    def test_example_exposes_all_outputs(self):
        images = {"REDUX_SIF": "/r.sif", "COBALT_SIF": "/c.sif", "AMBER_SIF": "/a.sif", "PURPLE_SIF": "/p.sif", "SAGE_SIF": "/s.sif", "PAVE_SIF": "/v.sif",
                  "ESVEE_SIF": "/sv.sif", "LINX_SIF": "/l.sif", "BAMTOOLS_SIF": "/b.sif",
                  "QSEE_SIF": "/q.sif", "ORANGE_SIF": "/o.sif"}
        images.update(CHORD_SIF="/h.sif", SIGS_SIF="/sigs.sif", CUPPA_SIF="/cuppa.sif")
        with patch.dict("os.environ", images, clear=True):
            workflow = runpy.run_path(ROOT / "example/workflow.py")
        self.assertEqual(set(workflow["analysis"].outputs), OUTPUTS)
        for name in ORANGE:
            self.assertEqual(workflow[name], workflow["analysis"].outputs[name])
        self.assertEqual(workflow["quality_report"], workflow["analysis"].outputs["qsee_report_pdf"])
        self.assertEqual(workflow["quality_tables"],
                         {name: workflow["analysis"].outputs[name] for name in QUALITY_TABLES})

    def test_same_window_required(self):
        count = runpy.run_path(ROOT / "example/check_ratios.py")["count_paired"]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work, "table.tsv.gz")
            for rows in ("", "1\t0\n0\t1", "nan\t1\n1\tinf", "-1\t-1", "0\t0"):
                with gzip.open(path, "wt") as stream:
                    stream.write("referenceGCRatio\ttumorGCRatio\n" + rows)
                with self.assertRaisesRegex(ValueError, "No window"):
                    count(path)
            with gzip.open(path, "wt") as stream:
                stream.write("tumorGCRatio\treferenceGCRatio\n0\t2\n0.5\t1.5\n")
            self.assertEqual(count(path), 1)
