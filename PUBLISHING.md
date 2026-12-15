# Publishing IV110 workflow updates

The repository archive is a local preparation artifact; nothing has been published automatically.

**Safe update:** Clone the current repository, unpack the archive, and copy new/updated files into the clone, preserving unrelated files and history. Review `git status` and `git diff` before committing. Do not force-push.

Run `python3 tests/check_repository.py` and `python3 tests/check_nanopore_workflows.py` before committing. If using the bundled PowerShell updater, it performs these checks when Python is available and requires explicit confirmation before pushing.

**Not production-ready:** MetaCentrum Nanopore submission is intentionally blocked due to defects in the unmodified source scripts; Terra WDL is untested with actual container images; Galaxy tool IDs are placeholders. See `docs/nanopore-workflow.md`.
