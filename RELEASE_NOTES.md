# SYNAPS Verifier GitHub Package

This folder is a clean, GitHub-ready package of the SYNAPS verification prototype.

Included:
- Web verifier source code under `webapp/`
- CLI wrapper at `bin/synaps-verifier`
- Example SYNAPS outputs under `example/`
- Demo 10-case input files under `outputs/manual-20260608-synaps-demo-test-cases/`
- Small reference mapping files under `reference_files/`
- Tests under `tests/webapp/`
- Demo static report under `demo_reports/openai_api_demo_two/`

Excluded:
- `.env` and API keys
- Local virtual environments
- SQLite runtime database
- Webapp job outputs and retrieval caches
- Large production BLAST/Foldseek/TrEMBL databases
- Python bytecode and OS metadata

Start here:
1. Copy `.env.example` to `.env` and add your OpenAI key.
2. Install dependencies with `pip install -r requirements-webapp.txt`.
3. Run the web UI with `uvicorn webapp.app:app --reload --app-dir .`.
4. Or run the CLI with `./bin/synaps-verifier run --compiled-json outputs/manual-20260608-synaps-demo-test-cases/synaps_demo_10_hypothetical_essential.tsv --out webapp/storage/jobs/demo --mode mock --force`.
