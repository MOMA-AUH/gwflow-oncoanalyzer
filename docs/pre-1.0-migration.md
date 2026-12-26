# Pre-1.0 release migration

The December 2026 migration assigned a minor release to each new analysis
tool and a patch release to changes in the use of an existing tool. The
workflow and wrapper code for each row stayed the same. The workflow pins
now refer to the replacement wrapper releases.

## Workflow releases

| Retired version | Replacement | Change |
| --- | --- | --- |
| v0.7.0 | v0.6.1 | Supply variant calls to PURPLE |
| v0.8.0 | v0.7.0 | Add somatic LINX |
| v0.9.0 | v0.7.1 | Retain additional PURPLE tables and plots |
| v0.10.0 | v0.7.2 | Add germline interpretation with LINX |
| v0.11.0 | v0.7.3 | Retain LINX visualization tables and plots |
| v0.12.0 | v0.8.0 | Add BAMTOOLS for both samples |

The original workflow releases through v0.6.0 are unchanged. The new
v0.7.0 and v0.8.0 use Conda build `py_1`. Build `py_0` of either version
belongs to the old history. The same distinction applies when reusing
v0.9.0 through v0.12.0. Start with a fresh environment and use the Linux
lock attached to the intended [release](https://github.com/MOMA-AUH/gwflow-oncoanalyzer/releases).
A lock from before the migration can reference retired artifacts.

## Standalone packages

| Package | Retired version | Replacement | Change |
| --- | --- | --- | --- |
| [PURPLE](https://github.com/MOMA-AUH/gwflow-hmftools-purple/releases) | v0.2.0 | v0.1.1 | Use variant calls and analyze drivers |
| PURPLE | v0.3.0 | v0.1.2 | Retain additional tables and plots |
| PURPLE | v0.4.0 | v0.1.3 | Retain segments |
| [LINX](https://github.com/MOMA-AUH/gwflow-hmftools-linx/releases) | v0.2.0 | v0.1.1 | Interpret germline structural variants |
| LINX | v0.3.0 | v0.1.2 | Render reportable clusters |

Both wrappers kept their original v0.1.0 release and runtime images.
