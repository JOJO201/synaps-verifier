# SYNAPS Verifier

SYNAPS Verifier is a lightweight verification layer for SYNAPS protein-function predictions. It does not replace SYNAPS tools. Instead, it takes existing SYNAPS outputs, builds a structured evidence packet for each protein, checks candidate functions against biological curation gates, optionally retrieves external evidence, and reports whether a function call should be `SEAL`, `REVIEW`, or `REJECT`.

The main user-facing output is a static HTML report that can be shared with collaborators.

## What It Does

- Normalizes SYNAPS outputs from BLAST, Foldseek, DeepGO-SE, ProteInfer, ProTrek, and CLEAN.
- Proposes concrete EC candidates when possible, e.g. `6.3.5.3`.
- Avoids promoting broad labels such as `hydrolase activity` into final calls unless evidence supports a specific EC.
- Verifies candidates using sequence, structure, model, GO, EC, Rhea, reaction, domain, active-site, literature, and document evidence.
- Produces curator-style decisions:
  - `SEAL`: strong enough to trust as a curated annotation.
  - `REVIEW`: plausible candidate, but missing evidence or conflicting evidence remains.
  - `REJECT`: candidate is unsupported or contradicted.
- Runs a bounded follow-up loop for `REVIEW` proteins.
- Exports JSON, TSV, benchmark summaries, GEM handoff files, and a static HTML report.

## Workflow

1. **Build evidence packet**
   - Collect tool outputs per protein.
   - Keep provenance for every evidence item.
   - Summarize top calls and key metrics instead of sending raw tables directly.

2. **Generate candidate functions**
   - Extract full EC, partial EC, GO terms, Rhea reactions, and function names.
   - Prefer specific EC candidates when available.
   - Keep broad family evidence as support, not as a final precise call.

3. **Verify candidates**
   - Check homology, structure similarity, specificity, reaction plausibility, domain/motif evidence, active-site consistency, and conflicts.
   - Use OpenAI only when the route requires adjudication or when `--force-llm` is enabled.
   - Use external public APIs to add curation evidence when useful.

4. **Run follow-up loop for REVIEW**
   - Identify missing evidence, such as missing homology, structure, reaction, domain, or active-site support.
   - Try lightweight local or API-based follow-up actions.
   - Re-run the verifier with augmented evidence.
   - Stop after a bounded number of rounds.

5. **Export report**
   - Show final call, candidate list, decision path, evidence tier, curation checks, per-tool analysis, follow-up actions, external evidence, and next actions.

## External API Evidence

The verifier can call public APIs to add evidence without installing large local databases:

- **UniProt REST API**
  - Retrieves reviewed/unreviewed status, EC, GO, Rhea, domains, and active/binding-site features for hit accessions.
- **Rhea REST API**
  - Retrieves reaction equations, ChEBI participants, EC mappings, GO terms, and PubMed IDs.
- **QuickGO API**
  - Retrieves GO definitions and EC/Rhea cross-references.
- **KEGG REST API**
  - Retrieves enzyme names, reaction context, substrates/products, pathways, and KO mappings.
- **InterPro API**
  - Retrieves protein family, domain, and site annotations for UniProt hit accessions.
- **ScanProsite REST API**
  - Scans query sequences for PROSITE motifs/profiles.

These API calls are cached under:

```text
webapp/storage/cache/external_api/
```

Disable them in CLI mode with:

```bash
--disable-external-apis
```

## Local Rerun Tools

The follow-up loop can also run local tools when enabled:

- BLAST rerun
- Foldseek rerun
- FoldDisco motif rerun
- TrEMBL BLAST rerun
- DIAMOND rerun
- KofamScan
- InterProScan
- Pfam HMM scan
- local PROSITE motif scan

Local reruns are disabled by default unless explicitly enabled:

```bash
--enable-local-reruns
```

The current lightweight demo setup may use demo-sized databases. Production recall requires real Swiss-Prot, TrEMBL, AFDB-SwissProt, Pfam, InterProScan, and related reference assets.

## Install

From the SYNAPS repository root:

```bash
python3 -m venv .webapp_venv
.webapp_venv/bin/pip install -r requirements-webapp.txt
```

Create a local `.env` file if using OpenAI:

```bash
OPENAI_API_KEY=your_api_key_here
OPENAI_MODEL=gpt-4.1-mini
OPENAI_TIMEOUT_SECONDS=60
```

Do not commit `.env`.

## Run the Web App

```bash
.webapp_venv/bin/uvicorn webapp.app:app --reload --app-dir .
```

Open:

```text
http://127.0.0.1:8000
```

The web page supports:

- loading the built-in 10-case demo dataset,
- uploading a compiled SYNAPS JSON/TSV,
- uploading raw SYNAPS tool files,
- selecting tools,
- enabling local reruns,
- enabling active-site/domain checks,
- exporting static HTML.

## Run as a CLI Tool

Smoke test without OpenAI:

```bash
./bin/synaps-verifier run-example \
  --out webapp/storage/jobs/cli_demo \
  --mode mock \
  --limit 10 \
  --force
```

Run the built-in demo with OpenAI:

```bash
OPENAI_MODEL=gpt-4.1-mini OPENAI_TIMEOUT_SECONDS=60 \
./bin/synaps-verifier run-example \
  --out webapp/storage/jobs/openai_demo \
  --mode openai \
  --limit 10 \
  --force
```

Run a compiled SYNAPS output:

```bash
./bin/synaps-verifier run \
  --compiled-json /absolute/path/to/SYNAPS_RESULTS.tsv \
  --out webapp/storage/jobs/my_run \
  --mode openai \
  --species "Mycobacterium tuberculosis" \
  --force
```

Run raw SYNAPS outputs:

```bash
./bin/synaps-verifier run \
  --raw-dir /absolute/path/to/SYNAPS/results \
  --mapping-file /absolute/path/to/protein_ID_map.json \
  --tools blast,foldseek,deepgose,proteinfer,protrek,clean \
  --out webapp/storage/jobs/my_raw_run \
  --mode openai \
  --force
```

Resume a run:

```bash
./bin/synaps-verifier resume --run webapp/storage/jobs/my_run
```

Show status:

```bash
./bin/synaps-verifier status --run webapp/storage/jobs/my_run
```

Regenerate exports:

```bash
./bin/synaps-verifier export --run webapp/storage/jobs/my_run
```

## Useful CLI Options

```bash
--limit 10                     # run a small subset first
--min-tool-results 3           # skip sparse proteins in demo mode
--force-llm                    # force OpenAI adjudication for all proteins
--enable-local-reruns          # allow BLAST/Foldseek/FoldDisco/etc reruns
--max-followup-rounds 3        # bounded follow-up depth
--enable-domain-scans          # enable local InterPro/Pfam/PROSITE scans
--disable-active-site-checks   # skip UniProt active-site conservation check
--disable-external-apis        # skip UniProt/Rhea/InterPro/KEGG/QuickGO/ScanProsite API evidence
```

## Demo Result

A small OpenAI-backed API demo was generated here:

```text
webapp/storage/jobs/openai_api_demo_two/verification_static_report.html
```

It contains two representative proteins:

- `YP_177755.1_794`: sealed full EC call `6.3.5.3`.
- `NP_215326.1_816`: full EC candidate `2.1.2.10`, kept as `REVIEW`, with follow-up reaction evidence from local EC/Rhea, Rhea REST, and KEGG REST.

This demonstrates the intended behavior: the system can recommend concrete EC candidates while still refusing to over-seal model-only or incomplete evidence.

## Main Outputs

Each run directory contains:

```text
synaps_verifier_manifest.json
verification_results.json
verification_overview.tsv
verification_tool_analysis.tsv
verification_followup_actions.tsv
verification_reaction_evidence.tsv
verification_domain_evidence.tsv
verification_literature.tsv
verification_documents.tsv
verification_benchmark.tsv
verification_gem_reactions.tsv
verification_nextflow_manifest.json
verification_static_report.html
```

For sharing with collaborators, use:

```text
verification_static_report.html
```

## Notes for Scaling

- Use `mock` mode for local smoke tests.
- Use `openai` mode for biological reasoning and literature/document adjudication.
- Use `--limit` before running large batches.
- Keep external API evidence enabled for small/medium curation demos.
- For thousands of proteins, use caching, resume mode, and a layered route:
  - local rules first,
  - OpenAI only for unresolved/conflicting cases,
  - stronger models only for difficult cases,
  - local databases for heavy BLAST/Foldseek-style searches.

