# Contributor guidance

- Keep source code independent from Google Drive paths; accept roots as CLI options.
- Never commit credentials, downloaded archives, full summary statistics, or results.
- Python code uses the standard library where practical and must expose a CLI `main`.
- Tests must use only the small files under `tests/fixtures`.
- Run `bash scripts/codex_smoke_test.sh` before committing.
- Reuse `genepi/` (harmonization, MR, coloc ABF, bounded downloads, column aliases);
  do not re-implement these in study scripts or inline workflow YAML.


<!-- managed-project-governance:start -->
## Managed project execution protocol (V4.2)
For owner-authorized managed Worker/continuation tasks, first read
[MASTER_RULES](.project-governance/MASTER_RULES.md),
[PROJECT_RULES](.project-governance/PROJECT_RULES.md), and
[scope mapping](.project-governance/PROJECT_SCOPE.json). Preserve existing
project-specific guidance. Verify the current central rule version and main
SHA using the authorized central repository and the read-only preflight:
`python .project-governance/preflight.py --repo OWNER/REPO --central AUTHORIZED_CENTRAL_REPO --project SCOPE_ID`.
Use the registered canonical registry/handoff/index and review recent PRs and
Actions. If preflight fails, do read-only diagnosis; do not mutate project
state until required evidence is available. Do not invent progress.
<!-- managed-project-governance:end -->
