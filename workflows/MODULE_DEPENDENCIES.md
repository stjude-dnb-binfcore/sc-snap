# Pipeline module dependencies (Sprocket WDL)

Sprocket enforces these edges via WDL `after` clauses in
`daedalus_from_cellranger.wdl`. Each arrow on the **spine** means the next
module starts only after the previous one **finishes successfully**.

**FastQC** and **Cell Ranger** are outside this WDL workflow but can be enabled
via `workflow_profile.run_fastqc` / `run_cellranger` in `launch-daedalus-downstream.sh`
(static LSF; parallel with each other; downstream waits on Cell Ranger's waiter job).
The WDL starts from
existing Cell Ranger outputs, then builds the summary TSV used for resource
estimation.

## Full pipeline graph

```mermaid
flowchart TD
    FQ[FastQC]
    CR[Cell Ranger]
    SUM[cellranger summary TSV]
    U[upstream]
    I[integrative optional]
    CL[cluster]
    CO[contamination optional]
    CT[cell_types]
    RS[rshiny]
    PU[project_updates optional]
    CP[clone optional]
    DE[de_go optional]

    FQ --> CR --> SUM --> U --> I --> CL --> CO --> CT --> DE --> RS --> PU
    CT --> CP
```

**Spine (sequential):**  
`summary → upstream → integrative (opt) → cluster → contamination (opt) → cell_types → de_go (opt) → rshiny → project_updates (opt)`

When `workflow_profile.run_de_go` is true, `de_go` must finish before `rshiny` and
`project_updates` start (WDL `after de_go`). Skipped `de_go` does not block those
modules.

**Parallel (optional, after `cell_types` only):** `clone_phylogeny` — does not
block `rshiny` or `project_updates`.

## WDL `after` targets

| Module | Waits for |
|--------|-----------|
| upstream | write_cellranger_summary |
| integrative | upstream |
| cluster | upstream, integrative (skipped integrative does not block) |
| contamination removal | cluster |
| cell_types | cluster, contamination removal (skipped contamination does not block) |
| rshiny | cell_types, de_go (skipped `de_go` does not block) |
| clone phylogeny | cell_types |
| de_go | cell_types |
| project_updates | upstream … cell_types, de_go (opt), rshiny; not clone phylogeny |

Optional toggles (`workflow_profile.run_*`) control which nodes run. Skipped
modules do not submit LSF jobs; WDL treats skipped `after` targets as satisfied.
If a skipped spine step produced files the next step needs, those files must
already exist from a prior run.
