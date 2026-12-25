import gzip
import runpy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gwflow_genomics
import gwflow_hmftools_amber
import gwflow_hmftools_cobalt
import gwflow_hmftools_redux
from gwflow import CompositeTask, Task, Workflow, task_template
from gwflow_oncoanalyzer import CobaltReference, CramSample, PurpleReference, ReduxReference, oncoanalyzer

ROOT = Path(__file__).resolve().parents[2]
IMAGES = {"redux": Path("/shared/redux.sif"), "cobalt": "/shared/cobalt.sif"}
BUDGET = {"cores": 2, "memory": "4g", "walltime": "00:30:00"}
JOBS = ("tumor_redux", "normal_redux", "cobalt")
RESOURCES = {name: dict(BUDGET, cores=i) for i, name in enumerate(JOBS, start=1)}


def build(**changes):
    args = dict(
        tumor=CramSample("Case-T", "T.cram", "T.crai"),
        normal=CramSample("Case-N", "N.cram", "N.crai"),
        redux_reference=ReduxReference("ref.fa", "ref.fai", "ref.dict", 38),
        cobalt_reference=CobaltReference("profile.cnp", 38),
        resources=RESOURCES,
        images=IMAGES,
    )
    return oncoanalyzer(**(args | changes))


@task_template
def mapping():
    task = Task(inputs=[])
    target = task.target("map", inputs=[], outputs=["out.cram", "out.crai"])
    target << "touch out.cram out.crai"
    for key in ("cram", "crai"):
        task.retain(key, source=target.output("out." + key), path="out." + key)
    return task


class CompositeTests(unittest.TestCase):
    def test_purple_exposes_copy_numbers_and_fit_alongside_both_profiles(self):
        reference = PurpleReference(Path("cache/genes.csv"), "cache/transcripts.csv")
        pair = build(amber_loci="sites.vcf", purple_reference=reference,
                     resources=dict(RESOURCES, amber=BUDGET, purple=BUDGET),
                     images=dict(IMAGES, amber="/a.sif", purple="/p.sif"))
        self.assertCountEqual(pair.inputs, [*build().inputs, "sites.vcf", Path("cache/genes.csv"),
                                            "cache/transcripts.csv"])
        outputs = {"purity", "somatic_copy_numbers", "gene_copy_numbers", "purple_qc"}
        for key in outputs:
            self.assertEqual(pair.retained[key].task_name, "purple")
        with tempfile.TemporaryDirectory() as work:
            handle = Workflow(working_dir=work).task(pair, key="both")
            self.assertEqual(set(handle.outputs), outputs | {"read_depth_ratios", "b_allele_frequencies"})

    def test_purple_requires_amber_reference_files_and_its_own_budget(self):
        cache = PurpleReference("genes.csv", "exons.csv")
        with self.assertRaisesRegex(ValueError, "amber_loci"):
            build(purple_reference=cache, resources=dict(RESOURCES, purple=BUDGET))
        with self.assertRaisesRegex(TypeError, "PurpleReference"):
            build(purple_reference="cache", amber_loci="sites.vcf")
        with self.assertRaisesRegex(ValueError, "gene_data"):
            PurpleReference("", "exons.csv")
        with self.assertRaisesRegex(ValueError, "trans_exon_data"):
            PurpleReference("genes.csv", None)
        with self.assertRaisesRegex(ValueError, "Missing resources keys: purple"):
            build(amber_loci="sites.vcf", resources=dict(RESOURCES, amber=BUDGET), purple_reference=cache)
        with self.assertRaisesRegex(ValueError, "Unknown images key 'purple'"):
            build(images=dict(IMAGES, purple="/p.sif"))
        with self.assertRaisesRegex(ValueError, "Unknown resources key 'purple'"):
            build(resources=dict(RESOURCES, purple=BUDGET))

    def test_amber_requires_both_loci_and_budget(self):
        resources = dict(RESOURCES, amber=BUDGET)
        with self.assertRaisesRegex(ValueError, "Missing resources keys: amber"):
            build(amber_loci="sites.vcf")
        with self.assertRaisesRegex(ValueError, "Unknown resources key 'amber'"):
            build(resources=resources)
        with self.assertRaisesRegex(ValueError, "Unknown images key 'amber'"):
            build(images=dict(IMAGES, amber="/a.sif"))
        with self.assertRaisesRegex(ValueError, "amber_loci"):
            build(amber_loci="", resources=resources, images=dict(IMAGES, amber="/a.sif"))
        with patch("gwflow_hmftools_amber.task._image", return_value="/a.sif") as image:
            build(amber_loci=Path("sites.vcf"), resources=resources)
            image.assert_called_once_with(None)

    def test_amber_shares_redux_alignments_and_reference_with_existing_tasks(self):
        resources = dict(RESOURCES, amber=dict(BUDGET, cores=4))
        images = dict(IMAGES, amber="/shared/amber.sif")
        with patch("gwflow_oncoanalyzer.task.redux", wraps=gwflow_hmftools_redux.redux) as redux, \
             patch("gwflow_oncoanalyzer.task.cobalt", wraps=gwflow_hmftools_cobalt.cobalt) as cobalt, \
             patch("gwflow_oncoanalyzer.task.amber", wraps=gwflow_hmftools_amber.amber) as amber:
            pair = build(amber_loci="sites.vcf.gz", resources=resources, images=images)
        self.assertEqual(redux.call_count, 2)
        amber.assert_called_once()
        args = amber.call_args.kwargs
        for role in ("tumor", "normal"):
            self.assertIs(args[role], cobalt.call_args.kwargs[role])
        self.assertEqual(args["reference"], gwflow_hmftools_amber.AmberReference(
            "ref.fa", "ref.fai", "sites.vcf.gz", 38))
        self.assertEqual(args["resources"], resources["amber"])
        self.assertEqual(args["image"], images["amber"])
        self.assertCountEqual(pair.inputs, [*build().inputs, "sites.vcf.gz"])
        self.assertEqual(set(pair.retained), {"read_depth_ratios", "b_allele_frequencies"})
        source = pair.retained["b_allele_frequencies"]
        self.assertEqual((source.task_name, source.name), ("amber", "b_allele_frequencies"))
        with tempfile.TemporaryDirectory() as work:
            handle = Workflow(working_dir=work).task(pair, key="both")
            self.assertEqual(set(handle.outputs), set(pair.retained))

    def test_public_interface_and_repeated_registration(self):
        self.assertIs(CramSample, gwflow_genomics.CramSample)
        self.assertIs(ReduxReference, gwflow_hmftools_redux.ReduxReference)
        self.assertIs(CobaltReference, gwflow_hmftools_cobalt.CobaltReference)
        pair = build()
        self.assertIsInstance(pair, CompositeTask)
        self.assertCountEqual(pair.inputs, ["T.cram", "T.crai", "N.cram", "N.crai",
                                            "ref.fa", "ref.fai", "ref.dict", "profile.cnp"])
        self.assertEqual(list(pair.retained), ["read_depth_ratios"])
        source = pair.retained["read_depth_ratios"]
        self.assertEqual((source.task_name, source.name), ("cobalt", "read_depth_ratios"))
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            for key in ("group_A", "group_B"):
                registered = workflow.task(pair, key=key)
                self.assertEqual(list(registered.outputs), ["read_depth_ratios"])
                output = registered.outputs["read_depth_ratios"]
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
        with patch("gwflow_hmftools_redux.task._image", return_value="/r.sif") as r, \
             patch("gwflow_hmftools_cobalt.task._image", return_value="/c.sif") as c:
            for images in (None, {}, {"redux": "/new.sif"}, {"cobalt": "/new.sif"}):
                r.reset_mock()
                c.reset_mock()
                build(images=images)
                self.assertEqual([call.args[0] for call in r.call_args_list], [(images or {}).get("redux")] * 2)
                c.assert_called_once_with((images or {}).get("cobalt"))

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
    def test_example_enables_paired_purple(self):
        images = {"REDUX_SIF": "/r.sif", "COBALT_SIF": "/c.sif", "AMBER_SIF": "/a.sif", "PURPLE_SIF": "/p.sif"}
        with patch.dict("os.environ", images, clear=True):
            workflow = runpy.run_path(ROOT / "example/workflow.py")
        self.assertIn("purity", workflow["analysis"].outputs)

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
