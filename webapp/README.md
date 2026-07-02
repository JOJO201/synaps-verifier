# SYNAPS Web Verifier

Internal prototype web app for protein-level verification of SYNAPS tool outputs.

## What it does

- lets you load the bundled example dataset or upload raw tool outputs
- lets you choose which tools participate in adjudication
- normalizes raw outputs into an internal evidence packet
- retrieves literature abstracts for each protein when using OpenAI mode
- retrieves document-level function snippets for `REVIEW` / uncertain / conflict cases
- retrieves lightweight external API evidence from UniProt, Rhea, QuickGO, KEGG, InterPro, and ScanProsite during follow-up
- runs a verifier per protein
- reports curation decisions: `SEAL`, `REJECT`, or `REVIEW`
- reports a benchmark-style summary comparing raw SYNAPS candidates with verifier outputs
- records provenance for each `SEAL`, including BLAST/Foldseek/Rhea/domain/literature evidence
- can optionally re-run TrEMBL BLAST and fill hit annotations from local maps or the UniProt REST API cache
- can optionally run local InterProScan, Pfam HMM, or PROSITE-like motif scans for unresolved `REVIEW` proteins
- accepts lightweight curator feedback (`agree`, `disagree`, `needs tool`) on protein detail pages
- exports overview TSV, tool analysis TSV, literature TSV, document TSV, benchmark TSV, GEM handoff TSV, Nextflow manifest JSON, static HTML, and per-protein JSON

## Run locally

Create and populate a local virtual environment:

```bash
python3 -m venv .webapp_venv
.webapp_venv/bin/pip install -r requirements-webapp.txt
```

Optional environment variables:

```bash
export OPENAI_API_KEY=...
export OPENAI_MODEL=gpt-5
export SYNAPS_WEBAPP_SYNC_JOBS=0
export SYNAPS_WEBAPP_USE_MOCK_VERIFIER=0
```

The web app also auto-loads a repo-local `.env` file at:

```text
/Users/ma047/Documents/snap/SYNAPS/.env
```

Example:

```bash
OPENAI_API_KEY="sk-..."
OPENAI_MODEL="gpt-5"
SYNAPS_WEBAPP_SYNC_JOBS=1
```

Production local rerun databases can be configured with:

```bash
BLAST_DB_PATH="/absolute/path/to/blast_db/uniprot_sprot"
BLAST_DB_LABEL="production"
FOLDSEEK_DB_PATH="/absolute/path/to/foldseek_db/afdb_swissprot"
FOLDSEEK_DB_LABEL="production"
FOLDSEEK_PDB_DIR="/absolute/path/to/query_pdbs"
```

Optional TrEMBL expansion requires both a BLAST DB and annotation maps:

```bash
TREMBL_BLAST_DB_PATH="/absolute/path/to/blast_db/uniprot_trembl"
TREMBL_DB_LABEL="production"
TREMBL_REF_DIR="/absolute/path/to/trembl_mapping_dir"
ENABLE_TREMBL_API_MAPPING=1
```

`TREMBL_REF_DIR` should ideally contain `trembl_go_dict.json`, `trembl_ec_dict.json`, and `trembl_rhea_dict.json`. If the BLAST DB is present but those maps are missing, the app can still activate TrEMBL expansion by fetching missing hit accessions from UniProt REST and caching the resulting GO / EC / Rhea annotations in:

```bash
TREMBL_API_CACHE_PATH="/absolute/path/to/trembl_accession_maps.json"
```

You can generate those maps from UniProt TrEMBL flat files or UniProt TSV exports:

```bash
python reference_files/mapping_scripts/generate_trembl_annotation_maps.py \
  --uniprot-dat /absolute/path/to/uniprot_trembl.dat.gz \
  --annotation-tsv /absolute/path/to/uniprot_trembl_annotations.tsv \
  --output-dir /absolute/path/to/trembl_mapping_dir
```

Either input is optional, but at least one is required. The output maps let a
`tr|ACCESSION|...` BLAST hit become usable GO / EC / Rhea curation evidence
instead of just a hit name.

For a production setup that also builds the TrEMBL BLAST database:

```bash
python reference_files/mapping_scripts/prepare_trembl_reference.py \
  --fasta /absolute/path/to/uniprot_trembl.fasta.gz \
  --uniprot-dat /absolute/path/to/uniprot_trembl.dat.gz \
  --output-root /absolute/path/to/reference_files/production/trembl \
  --build-blast-db
```

Or download and prepare the production assets in one explicit step:

```bash
python reference_files/mapping_scripts/download_trembl_reference.py \
  --download-root /absolute/path/to/downloads/uniprot \
  --output-root /absolute/path/to/reference_files/production/trembl
```

Then configure:

```bash
TREMBL_BLAST_DB_PATH="/absolute/path/to/reference_files/production/trembl/blast/uniprot_trembl"
TREMBL_REF_DIR="/absolute/path/to/reference_files/production/trembl/maps"
TREMBL_DB_LABEL="production"
```

Optional domain and active-site follow-up scans:

```bash
ENABLE_DOMAIN_SCANS=1
INTERPROSCAN_BIN="/absolute/path/to/interproscan.sh"
HMMSEARCH_BIN="/absolute/path/to/hmmsearch"
PFAM_HMM_PATH="/absolute/path/to/Pfam-A.hmm"
PROSITE_PATTERNS_PATH="/absolute/path/to/prosite_patterns.tsv"
```

The PROSITE pattern file can be a JSON array or a TSV with columns:

```text
id	name	pattern
PS00001	Example catalytic motif	[ST]-x(2)-[DE]
```

If you want to point at a different env file, set:

```bash
export SYNAPS_WEBAPP_ENV_FILE=/absolute/path/to/your.env
```

Run the app:

```bash
.webapp_venv/bin/uvicorn webapp.app:app --reload --app-dir .
```

Then open:

```text
http://127.0.0.1:8000
```

## Run as a batch tool

The verifier can also run without the web UI. This is the preferred mode for
repeated or larger batches because it writes a stable manifest, saves each
protein result incrementally in SQLite, supports resume, and regenerates the
same JSON / TSV / static HTML outputs used by the web app.

Smoke-test the packaged demo without OpenAI calls:

```bash
./bin/synaps-verifier run-example \
  --out webapp/storage/jobs/cli_demo \
  --mode mock \
  --limit 10 \
  --force
```

Run a compiled SYNAPS output:

```bash
./bin/synaps-verifier run \
  --compiled-json /absolute/path/to/sample_ALL_ANNOTATIONS.json \
  --mapping-file /absolute/path/to/protein_ID_map.json \
  --out runs/my_synaps_batch \
  --mode openai \
  --profile scalable
```

Run raw SYNAPS tool outputs from a directory containing files such as
`blast_hits_filtered.tsv`, `foldseek_hits_filtered.tsv`, and
`protein_ID_map.json`:

```bash
./bin/synaps-verifier run \
  --raw-dir /absolute/path/to/SYNAPS/results \
  --out runs/my_raw_batch \
  --mode openai \
  --tools blast,foldseek,deepgose,proteinfer,protrek,clean
```

Resume a partially completed run:

```bash
./bin/synaps-verifier resume --run runs/my_synaps_batch
```

Regenerate exports from an existing `verification_results.json`:

```bash
./bin/synaps-verifier export --run runs/my_synaps_batch
```

Print a compact summary:

```bash
./bin/synaps-verifier status --run runs/my_synaps_batch
```

Useful scalability options:

```bash
--limit 100                         # test a small subset first
--min-tool-results 3                # skip sparse proteins in a demo batch
--profile scalable                  # fast gates first, LLM only when needed
--profile thorough                  # enable local reruns and domain scans
--enable-local-reruns               # allow BLAST/Foldseek/etc follow-up reruns
--disable-active-site-checks        # skip UniProt residue conservation lookup
--disable-external-apis             # skip UniProt/Rhea/InterPro/KEGG/QuickGO/ScanProsite API evidence
```

Each batch directory contains:

```text
synaps_verifier_manifest.json
verification_results.json
verification_overview.tsv
verification_followup_actions.tsv
verification_reaction_evidence.tsv
verification_domain_evidence.tsv
verification_static_report.html
```

## Notes

- `mock` verifier mode is useful for development and tests.
- `openai` mode uses the Responses API with structured output and web search.
- Lightweight external API evidence is enabled by default and cached under `webapp/storage/cache/external_api/`; disable it for offline runs with `--disable-external-apis`.
- Document evidence V1 searches public sources only and extracts short function/conclusion snippets; it does not parse uploaded PDFs or perform full-text claim mining.
- Retrieval is cached both per protein and by shared accession / EC / domain evidence signatures, reducing repeated lookups across related proteins.
- TrEMBL expansion is optional and unreviewed; it can add candidate evidence from a real local TrEMBL BLAST DB, with GO / EC / Rhea supplied by local maps or UniProt REST cache, but should not seal a function by itself without supporting structure/reaction/domain evidence.
- Reaction-level evidence now records EC name, Rhea IDs, reaction equation, extracted substrate/cofactor context, and active-site/motif gaps when available from local mappings.
- Domain/motif evidence records Pfam/InterPro/PROSITE-like IDs, motif hints, and catalytic-residue hints when present in SYNAPS outputs; optional local InterProScan/Pfam/PROSITE scans can add those signals when SYNAPS outputs do not already include them.
- GEM handoff export is conservative: `should_include_in_gem=yes` only for sealed full EC calls with supported reaction evidence; candidate full EC calls are exported as `review`.
- V1 does not run UniPARC/MGnify BLAST, VESM/SPURS, active-site prediction, substrate prediction, or co-expression analysis; missing checks are surfaced as follow-up actions.
- Results are written under `webapp/storage/jobs/`.
