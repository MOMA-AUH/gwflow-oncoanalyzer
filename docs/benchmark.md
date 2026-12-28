# Compare paired whole-genome results

Use a matched GRCh38 Illumina pair approved for benchmarking. Run the same
tumor and normal CRAMs with this workflow and
[nf-core/oncoanalyser 3.0.1](https://github.com/nf-core/oncoanalyser/tree/20362dbcb24f8625e3266c3da0a811a3795e1c69)
in paired DNA mode. Record the input checksums, analysis options, tool versions,
reference release, and actual task resources. Use matching panels, cohort
percentiles, signatures, and a trusted GRCh38 CUPPA classifier. Keep all data
and reports in the approved environment.

The chromosome 21 example and test classifier are unsuitable for this
comparison. Differences in tumor-in-normal estimation, REDUX unmapping,
and the availability of viral features can affect agreement.

## Compare the two runs

Pass the separate ORANGE JSON files and PURPLE directories in the same order.
Use the named workflow outputs after cleanup. For example, with the paths
to the upstream results in the two environment variables, run the following
from the repository root.

```bash
group=/path/to/results/oncoanalyzer__group_A
tumor=YOUR_TUMOR_ID
python3 scripts/compare-wgs.py \
    "$group/orange/$tumor.orange.json" "$UPSTREAM_ORANGE_JSON" \
    "$group/purple" "$UPSTREAM_PURPLE_DIR" > comparison.json
```

The comparator checks pair identity, experiment type, and reference build.
It reports PURPLE QC, purity, ploidy, segment counts, CHORD status, signature
allocations, and the leading CUPPA class. Review missing results separately
from indeterminate classifications. Compare the QSEE WARN and FAIL rows
for both samples before interpreting any difference.

For each of the four PURPLE VCFs, it compares distinct PASS alleles by
chromosome, position, reference, and alternate allele, including END for
symbolic alleles. It also compares directional LINX fusion gene pairs.
The Jaccard index is the intersection size divided by the union size.
Two empty sets yield JSON `null`. Equivalent representations, shifted indels,
and breakpoints within a tolerance can still differ by this exact measure.
A high overlap alone cannot establish scientific or clinical validity.

## Record resource use

Run with a dedicated scratch directory and keep the scheduler job IDs.
For Slurm, export the job IDs as a comma-separated list in `JOB_IDS`.

```bash
sacct -j "$JOB_IDS" --parsable2 \
  --format=JobID,JobName,State,AllocCPUS,ElapsedRaw,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite \
  > usage.tsv
du -sk "$group" > retained-kib.txt
```

Include the batch steps when inspecting peak resident memory. I/O totals
measure traffic. Measure peak scratch occupancy separately during execution.
Keep failures and retries in the record. Use several representative pairs
before revising the job budgets.
