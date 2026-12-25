# gwflow-oncoanalyzer

Analyze a matched tumor and normal whole-genome pair in an existing gwflow
Workflow. The composite runs two independent HMFtools REDUX Tasks and one
paired COBALT Task. Its only public output is the compressed read-depth
ratio table. The alignment and segmentation files stay internal.

```text
tumor CRAM  + CRAI ── tumor_redux  ── BAM + BAI ──┐
                                                   ├── cobalt ── read_depth_ratios
normal CRAM + CRAI ── normal_redux ── BAM + BAI ──┘
```

This first implementation covers the read-depth portion of paired DNA
analysis. Scientific agreement with the upstream pipeline has not been evaluated.

## Register an analysis group

Use coordinate-sorted Illumina CRAMs with stored NM tags, fresh indexes,
and distinct sample names matching every read group's SM field in each
file. Supply matching GRCh38 references and the uncompressed GC profile.
Alignments and indexes can also be named upstream Task outputs.

```python
from gwflow import Workflow
from gwflow_oncoanalyzer import CobaltReference, CramSample, ReduxReference, oncoanalyzer

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
budget = {"cores": 2, "memory": "4g", "walltime": "00:20:00"}
analysis = gwf.task(
    oncoanalyzer(
        tumor=CramSample("tumour", "data/tumour.cram", "data/tumour.cram.crai"),
        normal=CramSample("normal", "data/normal.cram", "data/normal.cram.crai"),
        redux_reference=ReduxReference("data/chr21.fa", "data/chr21.fa.fai", "data/chr21.dict", 38),
        cobalt_reference=CobaltReference("data/chr21.cnp", 38),
        resources={"tumor_redux": budget, "normal_redux": budget, "cobalt": budget},
        images={"redux": "/shared/redux.sif", "cobalt": "/shared/cobalt.sif"},
    ),
    key="group_A",
)
table = analysis.outputs["read_depth_ratios"]
```

Use a unique Workflow key for each pair. The example budgets are for small
test inputs. Set `cores`, `memory`, and `walltime` for each job. Optional Slurm
fields are `account` and `queue`. The two REDUX jobs may run concurrently.
The tool packages own their images. Their development builds need absolute
local SIF paths. Omit either or both overrides to use the corresponding
release builds' digest-pinned defaults.

## Run the simulated chromosome 21 pair

Use x86-64 Linux, Python 3.12, gwflow 1.2.1 or a later 1.x version,
Apptainer, and the installed packages below. For local builds, export
`REDUX_SIF` and `COBALT_SIF` with absolute paths. Start local workers in
the example directory with `gwflow -b local workers -n 4 --max-memory 10g`
in another terminal. Use an empty data directory location for preparation.

The [preparation script](example/prepare.sh) downloads and verifies the
[nf-core simulated CRAMs and reference](https://github.com/nf-core/test-datasets/tree/1714059f55170f2958e63979145c105ed0457acb/data/genomics/homo_sapiens)
and the chr21 rows from [MorinLab's profile](https://www.bcgsc.ca/downloads/morinlab/hmftools-references/cobalt/GC_profile.1000bp.38.cnp).
It uses Samtools 1.25 to store NM tags and build fresh indexes outside
the Workflow. Run it once in the example directory.

```bash
cd example
bash prepare.sh
gwflow config set backend local
group=oncoanalyzer__group_A
gwflow run "$group"
gwflow wait "$group" --interval 2
gwflow clean "$group"
gwflow clean "$group" --delete
gwflow run
gwflow wait --interval 2
cat results/check_ratios/windows.txt
gwflow run
gwflow run "$group/cobalt" --force
gwflow wait "$group/cobalt" --interval 2
gwflow run "$group/cobalt" --force
gwflow wait "$group/cobalt" --interval 2
```

Cleanup preserves the original inputs and the exposed table. The first
full run computes only the [parent check](example/check_ratios.py). It
requires at least one window with finite, positive ratios for both samples.
The unchanged run submits no jobs. Forcing COBALT after cleanup regenerates
both alignments. Forcing it again reuses them. Both selections leave the
parent check alone. Run the full Workflow again to refresh the parent.

## Build and test a checkout

The Conda recipe pins build `0.1.0=py_0` of each dependency. CI uses the
following source revisions until the packages are published.

| Dependency | Commit | Tool in the dependency's image |
| --- | --- | --- |
| [gwflow-genomics](https://github.com/MOMA-AUH/gwflow-genomics/tree/be9ec31043b41d011f349e49ae1fc261c0c373dc) | `be9ec31043b4` | None |
| [gwflow-hmftools-redux](https://github.com/MOMA-AUH/gwflow-hmftools-redux/tree/c90fa83d062f8a682e61565ceaf940f22260e57f) | `c90fa83d062f` | `hmftools-redux=2.0.7=hdfd78af_1` |
| [gwflow-hmftools-cobalt](https://github.com/MOMA-AUH/gwflow-hmftools-cobalt/tree/cc0f98801fff7c8e26f90eb0ffe970073b3c71ff) | `cc0f98801fff` | `hmftools-cobalt=3.0=hdfd78af_1` |

With those sibling checkouts in the parent directory, use Conda with
conda-build, native Apptainer with local build privileges, and Samtools 1.25.
Run these commands from this repository's root.

```bash
scratch=$(mktemp -d)
bash scripts/build-dependencies.sh .. "$scratch"
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
export REDUX_SIF="$scratch/redux/runtime.sif"
export COBALT_SIF="$scratch/cobalt/runtime.sif"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda "$scratch/test" 1.2.1
```

The test reconstructs a fresh environment from the explicit Conda lock,
runs installed unit tests, and checks file identities, job submissions,
and attempts throughout the demonstration. See [the release guide](docs/releasing.md)
for public builds and verified platform locks.
