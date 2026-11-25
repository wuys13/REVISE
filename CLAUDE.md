# REVISE 2.0 on amanda-rak

- Read [接手与验收](docs/development/reconstruction-analysis/acceptance.md) and the project [README](README.md). This workspace handles REVISE reconstruction and delivery.
- Use `.venv/bin/python` and the installed REVISE CLI for code and synthetic checks. For data-backed work, use the authorized QZ environment and pin the input identities, route, code revision, and output root from the task record.
- Read existing state with `tools/revise-qz probe` before considering continuation. Match the Notebook and the run receipt. Treat transport failure or unavailable metadata as unresolved, and use an isolated output directory for a newly authorized reconstruction.
- Use `sample.yaml`, `raw.h5ad`, and `SVC.h5ad` for the downstream handoff. Confirm status and hashes from the relevant receipt, and report scientific evaluation at its documented stage.
- Start Claude Code from this project terminal in Orca on amanda-rak. Retain the normal approval behavior.
