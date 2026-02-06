# Ultimate Release Gate (Linux)

## Prerequisites

- Linux host with repository at `/data/workplace/wyx/MicrostateLedger`
- Existing local envs under `envs/` (no new external downloads)
- Writable directories:
  - `ultimate_test_runs/`
  - `reports/`

## One-command run

```bash
python scripts/ultimate_release_gate.py \
  --outdir ultimate_test_runs/ultimate_release_gate_$(date +%F) \
  --report-dir reports/ultimate_release_gate_$(date +%F) \
  --commands-log reports/ultimate_release_gate_$(date +%F)/commands.log \
  --seed 20260206 \
  --n-repeats 3
```

## Outputs

- `reports/ultimate_release_gate_YYYY-MM-DD/ULTIMATE_REPORT.md`
- `reports/ultimate_release_gate_YYYY-MM-DD/artifact_manifest.json`
- `reports/ultimate_release_gate_YYYY-MM-DD/commands.log`
- Per-gate JSON summaries:
  - `gate_3_1_install_cli.json`
  - `gate_3_2_schema_tx.json`
  - `gate_3_3_id_stability.json`
  - `gate_3_4_mapping.json`
  - `gate_3_5_docking_md_smoke.json`
  - `gate_3_6_anomaly_feedback.json`
  - `gate_3_7_perf1000.json`

## Notes

- Scope is Linux-only.
- Script reuses repository-local assets and existing environments.
- If any gate fails, inspect the corresponding `gate_*.json` and rerun with same arguments for deterministic replay.
