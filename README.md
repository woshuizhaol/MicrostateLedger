# MicrostateLedger

MicrostateLedger is a microstate version-control system for drug discovery workflows.
It provides stable IDs, provenance, atom mapping, and reproducible pipelines from RDKit -> Docking -> MD.

Key paths:
- `msl.toml`: project config
- `policies/default.yaml`: default policy
- `schemas/ledger.sql`: SQLite schema
- `objects/`: all artifacts
- `envs/`: per-tool isolated environments
- `bin/`: wrapper scripts to run tools in their own env

Minimal workflow:
1. `./bin/msl init`
2. `./bin/msl ingest "CCO"`
3. `./bin/msl perceive <compound_id>`
4. `./bin/msl enumerate <compound_id>`
5. `./bin/msl conformers <microstate_id> --n 50`
6. `./bin/msl dock-prep <microstate_id> <conformer_id>`
6.5 `./bin/msl dock-ingest <conformer_id> <pose.pdbqt> --score -7.5`
6.6 `./bin/msl dock-select <microstate_id> --k 20`
6.7 `./bin/msl select-final <microstate_id> --pose-id <pose_id>`
7. `./bin/msl charge <microstate_id> --method pype_resp --auto-qm --conformer-id <conformer_id>`
8. `./bin/msl md-param <microstate_id> --charges-json <charges.json>`
9. `./bin/msl md-feedback <microstate_id> <probe.sdf>`
10. `./bin/msl md-transition <microstate_id> <probe.sdf>`

PEAS/SEER/CCSF:
- Use PEAS mode for conformers: `./bin/msl conformers <microstate_id> --method peas --n 100`
- Enable SEER scoring: `./bin/msl conformers <microstate_id> --method peas --use-seer --seer-mode pos`
- Enable CCSF focusing and keep Top-k: `./bin/msl conformers <microstate_id> --method peas --use-ccsf --ccsf-topk 20`
- CCSF uses Keras 3 with TensorFlow backend; if the ML model cannot be loaded, a lightweight heuristic score is used for ranking.
- PEAS full pipeline supports experimental CCS: `./bin/msl conformers <microstate_id> --method peas --experimental-ccs 200.0`

Diff utilities:
- Microstate chemistry diff: `./bin/msl diff-microstate <M1> <M2>`
- Conformer geometry diff: `./bin/msl diff-conformer <X1> <X2>`
- Charge diff: `./bin/msl diff-charge <charges_a.json> <charges_b.json>`
- Pipeline run diff: `./bin/msl diff-pipeline <run_id_a> <run_id_b>`
- PROV-JSON export: `./bin/msl prov-export --output reports/prov.json`

Conformer selection:
- Use `--topk` to keep lowest-energy conformers (RDKit mode): `./bin/msl conformers <microstate_id> --n 50 --topk 10`

Maintenance:
- Clean invalid microstates (RDKit sanitize fail): `./bin/msl clean-invalid-microstates` (use `--dry-run` to report only)

Docking selection:
- Multi-metric ranking: `./bin/msl dock-select <microstate_id> --k 20 --by score,strain_energy,charge_quality`

Charge notes:
- `--auto-qm` supports real ESP from `psi4`/`orca` (HF/6-31G* by default for those engines).
- Example: `./bin/msl charge <M-ID> --method pype_resp --auto-qm --qm-engine psi4 --qm-theory "HF/6-31G*"`.
- ORCA requires `orca` and `orca_esp` in PATH; otherwise it will fall back to SQM.

Data management:
- DVC track artifacts: `./bin/msl dvc-track --path objects --path reports` (large paths may take time)
- DataLad dataset: `./bin/msl datalad-init --force` (needed for non-empty dirs) and `./bin/msl datalad-save --path objects`

Receptors & lwreg:
- Register receptor: `./bin/msl receptor-add <receptor.pdb> --name MyReceptor`
- Docking ingest with receptor: `./bin/msl dock-ingest <conformer_id> <pose.pdbqt> --receptor-path <receptor.pdb>`
- lwreg init/register: `./bin/msl lwreg-init` and `./bin/msl lwreg-register <compound_id>`

Demo:
- One-click end-to-end demo: `bash scripts/demo_full_pipeline.sh "CCO" demo_ethanol`
- Packaged demo (no repo needed): `msl demo CCO --out-dir ./demo_runs`

Charge notes:
- `charge` supports `gasteiger` (default), or importing external charges with `--charges-json` or `--mol2`.
- PyPE_RESP (AmberTools `py_resp.py`) supports two modes:
  1) `--auto-qm` (light SQM + synthetic ESP grid for pipeline validation)
  2) manual input: `--resp-input <resp.in> --espot <resp.espot>`

MD notes:
- `md-param` uses OpenFF Interchange; when `--charges-json` is provided, the charges are injected and used directly.

Packaging & CI:
- Editable install (dev): `pip install -e .[dev]`
- Run tests: `python -m pytest`
- License scan: `python scripts/license_scan.py --output reports/license_scan.json --project pyproject.toml --include-extras dev --allowlist licenses_allowlist.json --strict`
- Build sdist/wheel: `python -m build`

Release notes:
- License file: `LICENSE`
- CI workflow: `.github/workflows/ci.yml`


Resource fallback:
- Packaged resources: `msl/resources/{scripts,policies,schemas}`
- If repo files are missing, CLI will extract embedded resources to `~/.microstateledger/resources/<version>/` and run from there.
- Override cache location with `MSL_RESOURCE_CACHE`.


Demo env hints:
- Set `MSL_ENVS_BASE` to point at your tool envs directory.
- Set `MSL_CONDA` if `conda` is not on PATH.

