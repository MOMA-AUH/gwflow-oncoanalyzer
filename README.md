# gwflow-oncoanalyzer

Generate an ORANGE report for a matched tumor and normal Illumina
whole-genome pair on GRCh38. To try it, [run the simulated chromosome 21
pair](#run-the-simulated-chromosome-21-pair) and open
`results/oncoanalyzer__group_A/orange/tumour.orange.pdf` in the example
directory. This workflow is for research use. Scientific concordance with
upstream Oncoanalyser and clinical validity have not been established.

REDUX processes each CRAM independently. COBALT and AMBER profile the resulting
indexed BAMs. BAMTOOLS measures coverage separately for each sample.
SAGE calls somatic and germline variants in parallel, and
PAVE annotates both sets. ESVEE calls structural variants. PURPLE integrates
the calls with the profiles, and LINX interprets somatic and germline
structural variants. QSEE assesses quality across both samples.
CHORD estimates homologous recombination deficiency. SIGS fits mutational
signatures, and CUPPA predicts tumor type using DNA features.

```text
Paired CRAMs → REDUX × 2 ┬─ BAMTOOLS × 2
                         ├─ COBALT + AMBER ─────────┐
                         ├─ SAGE somatic  → PAVE ───┤
                         ├─ SAGE germline → PAVE ───┼─ PURPLE ┬─ LINX somatic → plots
                         └─ ESVEE ──────────────────┘        └─ LINX germline
REDUX + BAMTOOLS + COBALT + ESVEE + PURPLE → QSEE
PURPLE → CHORD + SIGS
PURPLE + LINX somatic → CUPPA
PURPLE + LINX (somatic, germline, plots) + QSEE + CHORD + SIGS + CUPPA → ORANGE
```

For versions published before the December 2026 renumbering, see the
[release migration table](docs/pre-1.0-migration.md).

## Extended DNA reporting in v0.12.0

For a paired GRCh38 run, add the arguments in
[example/dna_reporting.py](example/dna_reporting.py) to the existing call.
Omit them to keep the previous task graph. Provide the unpacked HMF 38
v3.0.1--3 misc directory and the GRIDSS 2.13.2 reference index matching
the FASTA basename. The workflow tracks individual reference files.

| Task | Default runtime | Retained output keys |
|---|---|---|
| peach | hmftools-peach 2.0.0 | peach_best, peach_all, peach_events, peach_gene_events, peach_qc |
| lilac | hmftools-lilac 2.0 | lilac_alleles, lilac_qc |
| virusbreakend | nf-core/gridss 2.13.2--1 | virusbreakend_vcf, virusbreakend_summary |
| virusinterpreter | hmftools-virus-interpreter 1.7.2 | virusinterpreter_annotated |

PEACH reads the normal genotype from the tumor-named PURPLE germline VCF.
LILAC uses both DNA BAMs without RNA. VirusInterpreter uses the tumor
BAMTOOLS summary, PURPLE purity and QC, and VIRUSBreakend summary.
Its annotated TSV feeds both CUPPA and ORANGE. ORANGE also receives the
PEACH best haplotypes, LILAC alleles and QC, and an optional primary tumor label.
ORANGE 5.0.3 leaves the numeric DOID empty when using primary_tumor_location.
The four new packages fetch digest-pinned public Apptainer images by default. Override individual images with absolute SIF paths in `images`.

## Upgrading to v0.11.1

Both SAGE calls can use the GRCh38 HMF 3.0.1--3 bundle without borrowing
`ActionableCodingPanel.38.bed` from an earlier release. To switch, remove
the first BED argument and name the three remaining inputs.

```python
sage_panel = SagePanel(
    high_confidence=high_confidence_bed,
    somatic_hotspots=somatic_vcf,
    germline_hotspots=germline_vcf,
)
```

Keep the existing `driver_panel` and `purple_reference` arguments to
`oncoanalyzer`. Both calls track `common/DriverGenePanel.38.tsv` and the
`ensembl_gene_data.csv` and `ensembl_trans_exon_data.csv` files from
`common/ensembl_data/`. Keep the separate high-confidence BED.

Existing calls with an explicit `panel` BED, including four positional
arguments, keep using that BED for SAGE. The driver TSV still serves the
other tools. Switching panels can change the regions called. Only the
germline call uses `-panel_only`.

## Upgrading to v0.11.0

Paired DNA analyses now include CHORD, SIGS, and CUPPA results in the
ORANGE research report. The workflow retains all eight interpretation
outputs and six REDUX calibration tables. SAGE and QSEE use the paired
calibration data, and PAVE and ESVEE consume additional annotation files.

**Breaking change.** Add job budgets for `chord`, `sigs`, and `cuppa`.
Supply `msi_jitter_sites`, `pave_annotations`, `esvee_annotations`,
`signatures`, and a trusted `cuppa_classifier`. Pickled models can execute
code. The example uses a test-only classifier, signature matrix, annotation
records, and cohort percentiles. Its results have no scientific meaning.

Use `0.11.0=py_1`. The retired pre-migration `0.11.0=py_0` corresponds
to v0.7.3.

## Upgrading to v0.10.0

Every pair now runs ORANGE 5.0.3. Access the report with `orange_pdf`,
`orange_json`, and `orange_bundle`. The ZIP includes the original PDF,
JSON, plots, and versions. All report inputs survive cleanup.

**Breaking change.** Add an `orange` job budget. No new input files are
required. This research-only report omits RNA and optional interpretation
modules, so some sections will be unavailable. The simulated chromosome 21
example uses test-only quality percentiles.

This release uses `0.10.0=py_1`. The retired pre-migration `0.10.0=py_0`
build corresponds to v0.7.2.

## Upgrading to v0.9.0

Every pair now runs QSEE 1.0 and retains two compressed tables, a PDF,
and a PNG. QSEE uses both BAMTOOLS reports, the tumor REDUX duplicate
frequency, the paired COBALT GC medians, ESVEE statistics, and the PURPLE fit.

**Breaking change.** Supply `qsee_cohort_percentiles` and a `qsee` job
budget. The example uses single-pair synthetic percentiles. Base quality
recalibration and microsatellite indel error metrics are excluded.

This release uses `0.9.0=py_1`. The retired pre-migration `0.9.0=py_0`
build corresponds to v0.7.1.

## Upgrading to v0.8.1

Use four more tables after cleanup. The workflow retains
`tumor_redux_duplicate_frequency`, `tumor_gc_medians`, `normal_gc_medians`,
and `esvee_discordant_stats` for paired quality assessment. The ESVEE
wrapper now uses v0.1.1. Existing calls, job budgets, and analysis
applications are unchanged.

## Upgrading to v0.8.0

Every pair now runs HMF BamMetrics 1.6.1 on both REDUX alignments.
Each sample contributes seven reports, including coverage of the driver genes.

**Breaking change.** Add separate `tumor_bamtools` and `normal_bamtools`
job budgets. Both tasks use the same BAMTOOLS image and reuse the existing
reference, Ensembl tables, and driver panel.

## Upgrading to v0.7.3

Get the reportable LINX plots from `linx_reportable_plots`. This ZIP contains
the cluster PNGs for ORANGE. Samples without reportable events can produce
a valid empty archive. The workflow also retains six visualization tables
and the PURPLE segment table.

**Breaking change.** Add a `linx_visualize` job budget. The task reuses the
LINX image and the existing profile, annotation, and reference inputs.

## Upgrading to v0.7.2

Every pair now runs germline LINX alongside somatic LINX. Six new tables
include germline disruptions, breakends, and a driver catalog.

**Breaking change.** Add a `linx_germline` job budget. Both tasks use the
same LINX image. The workflow reuses the panel and annotation files and
passes the indexed germline structural variants from PURPLE.

## Upgrading to v0.7.1

Every pair now retains two more PURPLE tables and eight PNG plots for ORANGE.
Use `chromosome_arm_copy_numbers`, `germline_amp_del`, and `plot_circos` to
access the tables and the final circos plot. The workflow now exposes 47
files. Existing calls need no changes. Allow extra runtime and storage for
the plots. This version prepares inputs for a later ORANGE report.

## Upgrading to v0.7.0

Every pair now runs LINX 2.3.1 after PURPLE. The workflow retains seven
additional reports covering somatic structural variants, gene fusions,
and drivers.

**Breaking change.** Add a `linx` job budget and supply `linx_annotations`
as a `LinxAnnotations` object. Use the protein features and transcript splice
tables from the same GRCh38 Ensembl cache as PURPLE, along with a matching
known fusions CSV. LINX reuses the driver panel.

This release covers somatic LINX only. The simulated example checks file
handling and workflow behavior. Scientific concordance with the upstream
workflow has not been evaluated.

## Upgrading to v0.6.1

PURPLE now uses the paired PAVE and ESVEE calls alongside AMBER and COBALT.
Every workflow retains four additional indexed VCFs and the somatic and
germline driver catalogs.

**Breaking change.** Supply the HMF gene panel TSV as `driver_panel`.
The workflow uses gwflow-hmftools-purple 0.1.1 and reuses the SAGE hotspots.
Scientific concordance with upstream has not been evaluated.

## Upgrading to v0.6.0

Every pair now runs ESVEE 2.0.1 in parallel with SAGE, AMBER, and COBALT,
exposing indexed somatic, germline, and unfiltered structural variant calls.

**Breaking change.** Add `esvee` to the job budgets. Provide a matching
BWA-MEM reference index as `bwa_image` to avoid rebuilding it for each pair.
ESVEE omits cohort panels, hotspot, repeat-mask, decoy, and unmapping resources.

## Upgrading to v0.5.0

Both SAGE call sets now run through PAVE 1.9.1. Each retains its original
and annotated VCF and Tabix index. PAVE uses the same Ensembl cache as PURPLE.

**Breaking change.** Pass `sage_pon` as a GRCh38 HMF panel of normals TSV
or gzipped TSV and add `pave_somatic` and `pave_germline` budgets.
Somatic PON filtering preserves flagged records. Inspect FILTER before
using a call. This version omits gnomAD, ClinVar, mappability, and blocklists.

## Upgrading to v0.4.0

Supply a `SagePanel` with two GRCh38 BED files and separate somatic and
germline hotspot VCFs. Add budgets for `sage_somatic` and `sage_germline`.
Both calls run on every pair. Germline calling is restricted to the panel.
The simulated example uses artificial panels and may yield empty VCFs.
SAGE skips BQR and microsatellite jitter adjustment because this REDUX
build omits the corresponding tables. Tumor-in-normal estimation is disabled.
Inspect each variant's FILTER field. Scientific agreement with the upstream
pipeline has not been evaluated.

## Register an analysis group

Use coordinate-sorted Illumina CRAMs with stored NM tags, fresh indexes,
and distinct sample names matching every read group's SM field in each
file. Supply matching GRCh38 references and the uncompressed GC profile.
Alignments and indexes can also be named upstream Task outputs.

```python
from gwflow import Workflow
from gwflow_oncoanalyzer import (
    CobaltReference, CramSample, EsveeAnnotations, LinxAnnotations, PaveAnnotations, PurpleReference,
    ReduxReference, SagePanel, oncoanalyzer,
)

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
budget = {"cores": 2, "memory": "4g", "walltime": "00:20:00"}
analysis = gwf.task(
    oncoanalyzer(
        tumor=CramSample("tumour", "data/tumour.cram", "data/tumour.cram.crai"),
        normal=CramSample("normal", "data/normal.cram", "data/normal.cram.crai"),
        redux_reference=ReduxReference("data/chr21.fa", "data/chr21.fa.fai", "data/chr21.dict", 38),
        cobalt_reference=CobaltReference("data/chr21.cnp", 38),
        amber_loci="chr21.test.vcf",
        purple_reference=PurpleReference("data/ensembl_gene_data.csv", "data/ensembl_trans_exon_data.csv"),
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
        bwa_image=None,  # Build a BWA-MEM index for this small fixture.
        driver_panel="data/drivers.tsv",
        qsee_cohort_percentiles="qsee.cohort.percentiles.tsv.gz",
        linx_annotations=LinxAnnotations(
            "data/ensembl_protein_features.csv", "data/ensembl_trans_splice_data.csv", "data/fusions.csv",
        ),
        resources={"tumor_redux": budget, "normal_redux": budget, "cobalt": budget,
                   "amber": budget, "purple": budget,
                   "sage_somatic": budget, "sage_germline": budget,
                   "pave_somatic": budget, "pave_germline": budget, "esvee": budget,
                   "tumor_bamtools": budget, "normal_bamtools": budget,
                   "linx": budget, "linx_germline": budget, "linx_visualize": budget,
                   "qsee": budget, "chord": budget, "sigs": budget,
                   "cuppa": budget, "orange": budget},
        images={"chord": "/shared/chord.sif", "sigs": "/shared/sigs.sif",
                "cuppa": "/shared/cuppa.sif", "qsee": "/shared/qsee.sif", "orange": "/shared/orange.sif",
                "bamtools": "/shared/bamtools.sif",
                "redux": "/shared/redux.sif", "cobalt": "/shared/cobalt.sif",
                "amber": "/shared/amber.sif", "purple": "/shared/purple.sif",
                "sage": "/shared/sage.sif", "pave": "/shared/pave.sif",
                "esvee": "/shared/esvee.sif", "linx": "/shared/linx.sif"},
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
tumor_summary = analysis.outputs["tumor_bamtools_summary"]
normal_summary = analysis.outputs["normal_bamtools_summary"]
ratios = analysis.outputs["read_depth_ratios"]
frequencies = analysis.outputs["b_allele_frequencies"]
fit = analysis.outputs["purity"]
circos = analysis.outputs["plot_circos"]
segments = analysis.outputs["somatic_copy_numbers"]
genes = analysis.outputs["gene_copy_numbers"]
qc = analysis.outputs["purple_qc"]
somatic = analysis.outputs["sage_somatic_vcf"], analysis.outputs["sage_somatic_tbi"]
germline = analysis.outputs["sage_germline_vcf"], analysis.outputs["sage_germline_tbi"]
annotated = analysis.outputs["pave_somatic_vcf"], analysis.outputs["pave_somatic_tbi"]
inherited = analysis.outputs["pave_germline_vcf"], analysis.outputs["pave_germline_tbi"]
structural = analysis.outputs["esvee_somatic_vcf"], analysis.outputs["esvee_somatic_tbi"]
discordant = analysis.outputs["esvee_discordant_stats"]
fusions = analysis.outputs["linx_fusions"]
drivers = analysis.outputs["linx_driver_catalog"]
plots = analysis.outputs["linx_reportable_plots"]
disruptions = analysis.outputs["linx_germline_disruptions"]
```

Every pair requires an `esvee` job budget. ESVEE exposes `esvee_somatic_vcf`,
`esvee_germline_vcf`, and `esvee_unfiltered_vcf` with matching `_tbi` keys.
Use a standard GRCh38 contig order. For real data supply a prebuilt BWA-MEM
index as `bwa_image` matching the FASTA. When omitted, ESVEE builds the
index in its working directory. Budget extra memory, time, and disk for this.
The simulated chr21 pair has no structural calls. Supply Illumina cohort
panels for single breakends (BED) and breakpoints (BEDPE), known hotspots
(BEDPE), RepeatMasker annotations, and the unmapping TSV through
`EsveeAnnotations`. A separate decoy index is optional. Only supply it if
it matches your resources.

Supply an HMF microsatellite sites TSV or TSV.gz for `msi_jitter_sites`.
Both REDUX tasks retain `bqr`, `jitter_params`, and `ms_table`, prefixed
with `tumor_redux_` or `normal_redux_`. Both SAGE modes use all six files.
QSEE consumes each sample's BQR and microsatellite count tables.

`PaveAnnotations` supplies ClinVar VCF and mappability BED to both modes.
Pass a combined gnomAD frequency CSV or a tuple of 24 HMF chromosome CSVs
in order (1 through 22, X, and Y) for somatic calls. The germline task
uses the blocklist BED and VCF. Inspect FILTER on every call.

Supply `amber_loci` as a GRCh38 candidate sites VCF (`.vcf` or `.vcf.gz`).
AMBER uses the FASTA and FAI from `redux_reference`.

Supply `purple_reference` with the gene and transcript/exon CSV files
from the same GRCh38 HMF Ensembl cache. PURPLE reuses the indexed reference, dictionary, and GC
profile. It reads frequencies, segments, and QC from AMBER along with
ratios and both sets of segments from COBALT. The purity table includes ploidy. Check `purple_qc` before using a fit.

This implements the paired copy-number analysis with
[PURPLE 4.4](https://github.com/hartwigmedical/hmftools/blob/purple-v4.4/purple/README.md).
Every pair requires a GRCh38 HMF driver gene panel TSV as `driver_panel`.
PURPLE consumes both AMBER and COBALT, both annotated PAVE call sets, and
the somatic and germline ESVEE calls. It uses the two SAGE hotspot lists.
PURPLE also exposes `chromosome_arm_copy_numbers`, `germline_amp_del`, and
eight plots for ORANGE. The plot keys are `plot_circos`, `plot_input`,
`plot_copy_number`, `plot_minor_allele`, `plot_purity_range`, `plot_clonality`,
`plot_rainfall`, and `plot_variant_copy_number`.

The additional variant keys are `somatic_drivers`,
`germline_drivers`, `somatic_vcf`, `germline_vcf`, `somatic_sv_vcf`,
and `germline_sv_vcf`. For each VCF, replace `_vcf` with `_tbi` to get its index.

LINX requires `linx_annotations` with protein features and transcript splice
positions from the matching HMF Ensembl cache and a GRCh38 known fusions
CSV. It reuses the gene and transcript tables and the driver panel. Reports
are `linx_svs`, `linx_clusters`, `linx_links`, `linx_breakends`, `linx_fusions`,
`linx_drivers`, and `linx_driver_catalog`. The germline task consumes PURPLE's
germline SV VCF and index and shares the same driver panel and Ensembl
cache. It exposes `linx_germline_svs`, `linx_germline_clusters`,
`linx_germline_links`, `linx_germline_breakends`, `linx_germline_disruptions`,
and `linx_germline_driver_catalog`. The visualizer uses six retained `linx_vis_*`
tables, `purple_segments`, the somatic driver catalog, and the AMBER and
COBALT profiles. The `linx_reportable_plots` ZIP contains the PNGs for
ORANGE. It can be empty, as in this simulated example. The workflow
omits nonreportable cluster plots and neoepitope reports.

Each BAMTOOLS task reads only its own REDUX BAM and index. Prefix each
metric with `tumor_bamtools_` or `normal_bamtools_` to select an output.
The seven metrics are `summary`, `coverage`, `flag_counts`, `frag_length`,
`partition_stats`, `gene_coverage`, and `exon_coverage`. Genome-wide
coverage uses a full GRCh38 denominator even for the chromosome 21
example. Expect warnings about the missing chromosomes in that example.

For QSEE, provide `qsee_cohort_percentiles` as a QSEE 1.0 cohort
percentiles TSV.gz for comparable Illumina WGS data. The file in
[the example](example/qsee.cohort.percentiles.tsv.gz) was trained on the
simulated pair alone and is for testing only. Expect low genome-wide
coverage warnings for both samples. Use `qsee_status` for the
quality checks, `qsee_vis_data` for the plot data, and `qsee_report_pdf`
or `qsee_report_png` for the rendered report.

### DNA interpretation

| Tool | Inputs | Retained results |
| --- | --- | --- |
| CHORD 2.1.2 | PURPLE somatic small and structural variant calls and the indexed FASTA | `chord_mutation_contexts`, `chord_prediction` |
| SIGS 1.2.1 | PURPLE somatic small variants and a 96-row signature CSV | `sigs_snv_counts`, `sigs_allocation` |
| CUPPA 2.5.1 | PURPLE calls, fit, and drivers, somatic LINX outputs, and a GRCh38 classifier | `cuppa_features`, `cuppa_predictions`, `cuppa_vis_data`, `cuppa_plot` |

**Use only trusted CUPPA classifier files.** Loading a pickle can execute
code. Verify its provenance before running the workflow. The simulated
classifier was fitted with [HMF mock training tables](https://github.com/hartwigmedical/hmftools/tree/fea25c613fa509763dd358bd73c7c27f66e15caf/cuppa/src/main/python/pycuppa/resources/mock_data/training_data)
and deliberately invented associations to exercise each plotting category.
Its SHA-256 is `ddfa836ac266c03e2e134f9f91b6f3d243a60c6626052ab4101c9ce0022dabfe`.
Use it only with the example. Expect an indeterminate CHORD status, empty
SIGS allocations, and a simulated CUPPA prediction.

[ORANGE 5.0.3](https://github.com/MOMA-AUH/gwflow-hmftools-orange)
uses the PURPLE fit and plots, both LINX interpretations, the reportable
LINX plot archive, the QSEE PNG, and the three DNA interpretations.
RNA, LILAC, PEACH, and virus interpretation remain outside this workflow.

| Output | File | Contents |
| --- | --- | --- |
| `orange_pdf` | `<tumor>.orange.pdf` | Research report |
| `orange_json` | `<tumor>.orange.json` | Original ORANGE results |
| `orange_bundle` | `<tumor>.orange.zip` | Both files, referenced plots, and versions |

In the bundle, use `versions.json` for the workflow version. ORANGE can
write the upstream label `OA_V3_0` to its JSON `pipelineVersion` field.
Plot paths starting with `/plot/` refer to the bundle's `plot/` directory.

Use a unique Workflow key for each pair. Provide all 20 job budgets in
`resources` as shown above. The example budgets are for small test inputs.
Set `cores`,
`memory`, and `walltime` for each job. Optional Slurm
fields are `account` and `queue`. The two REDUX jobs may run concurrently.
Development builds need absolute local SIF paths for each tool. Omit individual overrides to use the corresponding
release builds' digest-pinned defaults.

## Run the simulated chromosome 21 pair

Use x86-64 Linux, Python 3.12, gwflow 1.2.1 or a later 1.x version,
Apptainer, and the installed packages below. For local builds, export
`REDUX_SIF`, `BAMTOOLS_SIF`, `COBALT_SIF`, `AMBER_SIF`, `SAGE_SIF`, `PAVE_SIF`, `ESVEE_SIF`, `LINX_SIF`, `QSEE_SIF`,
`CHORD_SIF`, `SIGS_SIF`, `CUPPA_SIF`, `ORANGE_SIF`, and `PURPLE_SIF` with absolute paths.
Start local workers in the
example directory with `gwflow -b local workers -n 4 --max-memory 10g`
in another terminal. Use an empty data directory location for preparation.

The [preparation script](example/prepare.sh) downloads and verifies the
[nf-core simulated CRAMs and reference](https://github.com/nf-core/test-datasets/tree/1714059f55170f2958e63979145c105ed0457acb/data/genomics/homo_sapiens)
and the chr21 rows from [MorinLab's profile](https://www.bcgsc.ca/downloads/morinlab/hmftools-references/cobalt/GC_profile.1000bp.38.cnp).
It also writes a synthetic Ensembl cache with one invented gene per
chromosome because SAGE and PURPLE look up all 24 chromosomes. Use those files
only for the simulated example. The script uses Samtools 1.25 to store NM tags and build fresh indexes outside
the Workflow. Run it once in the example directory.

The [eight test sites](example/chr21.test.vcf) were selected from a pileup
of the simulated normal sample. Six yield paired B-allele frequencies after
REDUX. Use these sites only with this fixture. For real data, supply a
build-matched [AMBER loci panel](https://github.com/hartwigmedical/hmftools/blob/amber-v4.3/amber/README.md#mandatory-arguments).

```bash
cd example
bash prepare.sh
gwflow config set backend local
group=oncoanalyzer__group_A
gwflow run "$group"
gwflow wait "$group" --interval 2
ls "results/$group/orange/"
```

Open `tumour.orange.pdf` in the listed directory. Both samples have low
coverage in this simulated example. The report bundle includes the eight
PURPLE plots, the QSEE quality plot, and the CUPPA summary plot.

### Verify cleanup and selective reruns

To repeat the installed test, continue in the same shell.

```bash
gwflow clean "$group"
gwflow clean "$group" --delete
gwflow run
gwflow wait --interval 2
cat results/check_ratios/windows.txt
gwflow run
gwflow run "$group/orange" --force
gwflow wait "$group/orange" --interval 2
gwflow run "$group/qsee" --force
gwflow wait "$group/qsee" --interval 2
gwflow run "$group/cobalt" --force
gwflow wait "$group/cobalt" --interval 2
gwflow run "$group/cobalt" --force
gwflow wait "$group/cobalt" --interval 2
gwflow run "$group/amber" --force
gwflow wait "$group/amber" --interval 2
gwflow run "$group/purple" --force
gwflow wait "$group/purple" --interval 2
gwflow run "$group/purple" --force
gwflow wait "$group/purple" --interval 2
gwflow run "$group/linx" --force
gwflow wait "$group/linx" --interval 2
gwflow run "$group/linx_germline" --force
gwflow wait "$group/linx_germline" --interval 2
gwflow run "$group/linx_visualize" --force
gwflow wait "$group/linx_visualize" --interval 2
gwflow run "$group/tumor_bamtools" --force
gwflow wait "$group/tumor_bamtools" --interval 2
gwflow run "$group/normal_bamtools" --force
gwflow wait "$group/normal_bamtools" --interval 2
gwflow run "$group/qsee" --force
gwflow wait "$group/qsee" --interval 2
for tool in chord sigs cuppa; do
    gwflow run "$group/$tool" --force
    gwflow wait "$group/$tool" --interval 2
done
gwflow run "$group/orange" --force
gwflow wait "$group/orange" --interval 2
cat "results/$group/purple/tumour.purple.qc"
ls "results/$group/qsee/tumour.qsee.vis.report.pdf"
```

Cleanup preserves the original inputs and all 100 exposed files. The first
full run computes only the [parent check](example/check_ratios.py). It
requires at least one window with finite, positive ratios for both samples.
The unchanged run submits no jobs. The retained files are enough to
regenerate ORANGE or QSEE after cleanup. Forcing ORANGE alone leaves
its inputs untouched. After forcing QSEE, rerun ORANGE to include the
new quality plot.
Forcing COBALT after cleanup regenerates
both alignments. Forcing COBALT again or forcing AMBER reuses them.
Each profiler selection leaves the other branch and the parent check alone.
The regenerated alignments invalidate both SAGE calls and their PAVE
annotations, as well as ESVEE. Forcing PURPLE refreshes those five tasks
and the fit. Forcing PURPLE again reruns only the fit.
Forcing either LINX annotation task reruns only that interpretation.
Forcing the visualizer then rerenders only the reportable plots.
Each BAMTOOLS selection refreshes only the requested sample once its
REDUX alignment is available.
After PURPLE and LINX have been refreshed, each interpretation can be
regenerated independently. Rerun ORANGE to include updated results.
Run the full Workflow again to refresh the parent.

For a full-genome evaluation, see the [benchmark procedure](docs/benchmark.md)
and [comparison script](scripts/compare-wgs.py). The integration fixture tests
execution and file handling on simulated data.

## Build and test a checkout

The recipe pins gwflow-hmftools-purple `0.1.3=py_0`, LINX, ESVEE, and
SAGE and ORANGE `0.1.2=py_0`, REDUX, QSEE, PAVE, CUPPA, PEACH, LILAC, VIRUSBreakend, and VirusInterpreter `0.1.1=py_0`, and the remaining extensions
at `0.1.0=py_0`. CI builds the
following source revisions locally. Release testing uses the published builds.

| Dependency | Revision | Tool in the dependency's image |
| --- | --- | --- |
| [gwflow-hmftools-peach](https://github.com/MOMA-AUH/gwflow-hmftools-peach/tree/f924aaac4d6b509d49b82985b4f56300b0a5dc6d) | `f924aaac4d6b` | `hmftools-peach=2.0.0=hdfd78af_1` |
| [gwflow-hmftools-lilac](https://github.com/MOMA-AUH/gwflow-hmftools-lilac/tree/0333a507eeba49575a2bb374886424b107e1e3ea) | `0333a507eeba` | `hmftools-lilac=2.0=hdfd78af_0` |
| [gwflow-hmftools-virusinterpreter](https://github.com/MOMA-AUH/gwflow-hmftools-virusinterpreter/tree/b9ae1ca5a4b635e77c0d288478c16d4024ce2010) | `b9ae1ca5a4b6` | `hmftools-virus-interpreter=1.7.2=hdfd78af_0` |
| [gwflow-hmftools-virusbreakend](https://github.com/MOMA-AUH/gwflow-hmftools-virusbreakend/tree/feca7e6132b39a464e947d8522cb860fef6af2ee) | `feca7e6132b3` | `nf-core/gridss:2.13.2--1` |
| [gwflow-genomics](https://github.com/MOMA-AUH/gwflow-genomics/tree/93ab96f2ad51f0f3775777e267810c114d98511f) | `93ab96f2ad51` | None |
| [gwflow-hmftools-redux](https://github.com/MOMA-AUH/gwflow-hmftools-redux/tree/198b2c8f568bbbd8f2ccf81fd9abe25b2d18eb92) | `198b2c8f568b` | `hmftools-redux=2.0.7=hdfd78af_1` |
| [gwflow-hmftools-cobalt](https://github.com/MOMA-AUH/gwflow-hmftools-cobalt/tree/2b04f4eadc4428485e4710abb975f4a8adc4645a) | `2b04f4eadc44` | `hmftools-cobalt=3.0=hdfd78af_1` |
| [gwflow-hmftools-bamtools](https://github.com/MOMA-AUH/gwflow-hmftools-bamtools/tree/70002c210524635a8aa87fb3fdfea893fe86344f) | `70002c210524` | `hmftools-bam-tools=1.6.1=hdfd78af_0` |
| [gwflow-hmftools-amber](https://github.com/MOMA-AUH/gwflow-hmftools-amber/tree/433113ae26d31dd75172c5b8940ee2e995b069a5) | `433113ae26d3` | `hmftools-amber=4.3=hdfd78af_1` |
| [gwflow-hmftools-sage](https://github.com/MOMA-AUH/gwflow-hmftools-sage/tree/0c1c08caf2b96e4e4ef29fa46f6efaa880de9080) | `0c1c08caf2b9` | `hmftools-sage=5.0.2=hdfd78af_1` |
| [gwflow-hmftools-pave](https://github.com/MOMA-AUH/gwflow-hmftools-pave/tree/56ba531347c203a9f2df67128f2aa038235318e6) | `56ba531347c2` | `hmftools-pave=1.9.1=hdfd78af_1` |
| [gwflow-hmftools-esvee](https://github.com/MOMA-AUH/gwflow-hmftools-esvee/tree/6a63cfebb55b1f01323e756aa004fca87994c912) | `6a63cfebb55b` | `hmftools-esvee=2.0.1=hdfd78af_2` |
| [gwflow-hmftools-linx](https://github.com/MOMA-AUH/gwflow-hmftools-linx/tree/d6684d09a62116d6867be6038d9cb09996a71415) | `d6684d09a621` | `hmftools-linx=2.3.1=hdfd78af_1` |
| [gwflow-hmftools-chord](https://github.com/MOMA-AUH/gwflow-hmftools-chord/tree/0592fbba9f4363db0b7c82882dd46d14d4d1e939) | `0592fbba9f43` | `hmftools-chord=2.1.2=hdfd78af_1` |
| [gwflow-hmftools-sigs](https://github.com/MOMA-AUH/gwflow-hmftools-sigs/tree/5787c3555f270161d95aba48621a0d8de0df74ed) | `5787c3555f27` | `hmftools-sigs=1.2.1=hdfd78af_2` |
| [gwflow-hmftools-cuppa](https://github.com/MOMA-AUH/gwflow-hmftools-cuppa/tree/7b9b977e63bc89a45619cddc0217177428b7508c) | `7b9b977e63bc` | `hmftools-cuppa=2.5.1=py311r42hdfd78af_1` |
| [gwflow-hmftools-qsee](https://github.com/MOMA-AUH/gwflow-hmftools-qsee/tree/2c73ecdef33d9081e9a3d6af7bf58ebe932f20d9) | `2c73ecdef33d` | `hmftools-qsee=1.0=hdfd78af_0` |
| [gwflow-hmftools-orange](https://github.com/MOMA-AUH/gwflow-hmftools-orange/tree/d1edce2f4b71d1c415c3551f33ccbf36decdaa93) | `d1edce2f4b71` | `hmftools-orange=5.0.3=hdfd78af_0` |
| [gwflow-hmftools-purple](https://github.com/MOMA-AUH/gwflow-hmftools-purple/tree/620017313bee9d3e3ccec1bb6136f142f7dcc69f) | `620017313bee` | `hmftools-purple=4.4=hdfd78af_1` |

With those sibling checkouts in the parent directory, use Conda with
conda-build, native Apptainer with local build privileges, and Samtools 1.25.
Run these commands from this repository's root.

```bash
scratch=$(mktemp -d)
bash scripts/build-dependencies.sh .. "$scratch"
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
export REDUX_SIF="$scratch/redux/runtime.sif"
export BAMTOOLS_SIF="$scratch/bamtools/runtime.sif"
export COBALT_SIF="$scratch/cobalt/runtime.sif"
export AMBER_SIF="$scratch/amber/runtime.sif"
export SAGE_SIF="$scratch/sage/runtime.sif"
export PAVE_SIF="$scratch/pave/runtime.sif"
export ESVEE_SIF="$scratch/esvee/runtime.sif"
export LINX_SIF="$scratch/linx/runtime.sif"
export QSEE_SIF="$scratch/qsee/runtime.sif"
export CHORD_SIF="$scratch/chord/runtime.sif"
export SIGS_SIF="$scratch/sigs/runtime.sif"
export CUPPA_SIF="$scratch/cuppa/runtime.sif"
export ORANGE_SIF="$scratch/orange/runtime.sif"
export PURPLE_SIF="$scratch/purple/runtime.sif"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda "$scratch/test" 1.2.1
```

The test reconstructs a fresh environment from the explicit Conda lock,
runs installed unit tests, and checks file identities, job submissions,
and attempts throughout the demonstration. See [the release guide](docs/releasing.md)
for public builds and verified platform locks.
