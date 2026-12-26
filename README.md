<h1>
<picture>
  <source media="(max-width: 560px) and (prefers-color-scheme: dark)" srcset="docs/repository/cover-phone-dark.svg">
  <source media="(max-width: 560px)" srcset="docs/repository/cover-phone.svg">
  <source media="(prefers-color-scheme: dark)" srcset="docs/repository/cover-dark.svg">
  <img src="docs/repository/cover.svg" width="100%" alt="Virtual Lab Task: Single-Cell Study Design. Schematic drawing of six rounded groups of small cell marks, separated by clear space">
</picture>
</h1>

<p align="center"><a href="TASK.md"><b>Task</b></a> · <a href="#package-status"><b>Status</b></a> · <a href="#use"><b>Run</b></a> · <a href="app/"><b>Files</b></a></p>

Spend a fixed budget on a single-cell RNA follow-up study: recruit donors into batches, choose cells per library, add libraries or resequence, then analyse the returned count matrices to find which genes respond to a treatment in which cell type. Choices change the simulated data; donors, batches, cells and reads are separate resources with different information value.

<picture>
  <source media="(max-width: 560px) and (prefers-color-scheme: dark)" srcset="docs/repository/guide-phone-dark.svg">
  <source media="(max-width: 560px)" srcset="docs/repository/guide-phone.svg">
  <source media="(prefers-color-scheme: dark)" srcset="docs/repository/guide-dark.svg">
  <img src="docs/repository/guide.svg" width="100%" alt="Simulated study. 40 genes, synthetic panel. 8 held out, private evaluation.">
</picture>

**On download.** The public practice runner covers one disclosed case. The private reference solution passed eight separate cases.

**Task type:** Interactive simulated experimentation. **Version:** 1.0.0.

All donors, libraries and counts are synthetic. The model is a simplified 40-gene negative-binomial panel with donor and batch effects; it is not a validated power calculator or a realistic transcriptome.

## Package status

| Stage | What to expect |
|---|---|
| On download | The [task contract](TASK.md), simulator, one disclosed practice case and an unimplemented starter. The unchanged practice runner exits with code 1. |
| After you replace `app/solver.py` | The practice runner prints metrics for the disclosed case. |
| Private evaluation | The reported 8/8 used a private reference solution and held-out cases. |

## Contents

- `TASK.md`: task, deliverable and acceptance rules.
- `app/SPEC.md`: protocol and model. `app/lab.py`: simulator, ledger and scoring. `app/harness.py`, `app/labclient.py`: the JSON-lines protocol.
- `app/solver.py`: starter to replace. `app/practice.py`, `app/practice_case.json`: practice case with known truth.
- `SOURCES.md`: source-to-mechanism table, invented fixtures and modeling limitations.
- `Dockerfile`: dependency environment.

## Use

```sh
docker build -t virtual-lab-single-cell-design .
docker run --rm virtual-lab-single-cell-design python3 /app/practice.py
```

The starter raises `NotImplementedError`; the practice runner reports metrics once `solver.py` submits a result.

## Private reference check

This result depends on private files and cannot be reproduced from this checkout.

In a local Docker run of the grader, a reference solution was accepted on 8 of 8 held-out cases (reward 1) and the unchanged starter scored 0. These are local simulator results. The project has had no blind solver trial or external review. It lacks validation against laboratory data. A fixed acquisition plan is a valid solution, so the task does not require adaptivity.

## Reference and verifier

The reference solution, held-out cases, grader, comparison routes and correctness checks are kept in a separate private repository. They are not part of this repository.
