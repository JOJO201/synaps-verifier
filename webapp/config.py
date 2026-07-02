from __future__ import annotations

import os
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
WEBAPP_ROOT = REPO_ROOT / "webapp"
STORAGE_ROOT = WEBAPP_ROOT / "storage"
JOBS_ROOT = STORAGE_ROOT / "jobs"
DB_PATH = STORAGE_ROOT / "webapp.sqlite3"
REFERENCE_DIR = REPO_ROOT / "reference_files"
EXAMPLE_ROOT = REPO_ROOT / "example" / "20_unknown_function_bacteria"
TEMPLATE_DIR = WEBAPP_ROOT / "templates"
STATIC_DIR = WEBAPP_ROOT / "static"
CACHE_ROOT = STORAGE_ROOT / "cache"


def _strip_optional_quotes(value: str) -> str:
    if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
        return value[1:-1]
    return value


def _load_dotenv_if_present() -> None:
    env_file = os.environ.get("SYNAPS_WEBAPP_ENV_FILE", str(REPO_ROOT / ".env"))
    env_path = Path(env_file)
    if not env_path.exists():
        return

    for raw_line in env_path.read_text().splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[7:].strip()
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        if not key or key in os.environ:
            continue
        os.environ[key] = _strip_optional_quotes(value.strip())


_load_dotenv_if_present()


def _env_bool(name: str, default: str = "0") -> bool:
    return os.environ.get(name, default).strip().lower() in {"1", "true", "yes", "on"}


def _env_int(name: str, default: int) -> int:
    try:
        return int(os.environ.get(name, str(default)))
    except ValueError:
        return default


def _env_float(name: str, default: float) -> float:
    try:
        return float(os.environ.get(name, str(default)))
    except ValueError:
        return default

DEFAULT_ALLOWED_LITERATURE_DOMAINS = [
    "pubmed.ncbi.nlm.nih.gov",
    "pmc.ncbi.nlm.nih.gov",
    "openalex.org",
    "doi.org",
    "europepmc.org",
]

MAX_PROTEINS_PER_JOB = int(os.environ.get("MAX_PROTEINS_PER_JOB", "200"))
MAX_LITERATURE_ITEMS_PER_PROTEIN = int(
    os.environ.get("MAX_LITERATURE_ITEMS_PER_PROTEIN", "3")
)
LITERATURE_REQUEST_TIMEOUT_SECONDS = int(
    os.environ.get("LITERATURE_REQUEST_TIMEOUT_SECONDS", "12")
)
OPENAI_MODEL = os.environ.get("OPENAI_MODEL", "gpt-5")
OPENAI_API_KEY = os.environ.get("OPENAI_API_KEY", "")
OPENAI_TIMEOUT_SECONDS = _env_float("OPENAI_TIMEOUT_SECONDS", 60.0)
NCBI_API_EMAIL = os.environ.get("NCBI_API_EMAIL", "")
NCBI_API_TOOL = os.environ.get("NCBI_API_TOOL", "synaps_web_verifier")
SYNC_JOB_PROCESSING = os.environ.get("SYNAPS_WEBAPP_SYNC_JOBS", "0") == "1"
USE_MOCK_VERIFIER = os.environ.get("SYNAPS_WEBAPP_USE_MOCK_VERIFIER", "0") == "1"
ENABLE_RETRIEVAL_CACHE = _env_bool("ENABLE_RETRIEVAL_CACHE", "1")
ENABLE_LOCAL_RERUN_CACHE = _env_bool("ENABLE_LOCAL_RERUN_CACHE", "1")
ENABLE_EXTERNAL_EVIDENCE_APIS = _env_bool("ENABLE_EXTERNAL_EVIDENCE_APIS", "1")
EXTERNAL_API_TIMEOUT_SECONDS = _env_int("EXTERNAL_API_TIMEOUT_SECONDS", 15)
EXTERNAL_API_USER_AGENT = os.environ.get(
    "EXTERNAL_API_USER_AGENT",
    "SYNAPS-Web-Verifier/1.0 (+https://github.com/HPower126/SYNAPS)",
)

ENABLE_LOCAL_TOOL_RERUNS = _env_bool("ENABLE_LOCAL_TOOL_RERUNS", "0")
ENABLE_DOMAIN_SCANS = _env_bool("ENABLE_DOMAIN_SCANS", "0")
ENABLE_ACTIVE_SITE_CHECKS = _env_bool("ENABLE_ACTIVE_SITE_CHECKS", "0")
FOLLOWUP_MAX_ROUNDS = _env_int("FOLLOWUP_MAX_ROUNDS", 3)

LOCAL_BLASTP_BIN = Path("/opt/homebrew/bin/blastp")
BLASTP_BIN = os.environ.get(
    "BLASTP_BIN", str(LOCAL_BLASTP_BIN) if LOCAL_BLASTP_BIN.exists() else "blastp"
)
DEMO_BLAST_DB_PATH = REFERENCE_DIR / "blast_db" / "uniprot_sprot"
BLAST_DB_PATH = Path(
    os.environ.get("BLAST_DB_PATH", str(DEMO_BLAST_DB_PATH))
)
BLAST_DB_LABEL = os.environ.get(
    "BLAST_DB_LABEL",
    "demo" if BLAST_DB_PATH == DEMO_BLAST_DB_PATH else "production",
)
_TREMBL_BLAST_DB_VALUE = os.environ.get("TREMBL_BLAST_DB_PATH", "").strip()
TREMBL_BLAST_DB_PATH = Path(_TREMBL_BLAST_DB_VALUE) if _TREMBL_BLAST_DB_VALUE else None
TREMBL_DB_LABEL = os.environ.get(
    "TREMBL_DB_LABEL",
    "production" if TREMBL_BLAST_DB_PATH else "not_configured",
)
TREMBL_REF_DIR = Path(os.environ.get("TREMBL_REF_DIR", str(REFERENCE_DIR)))
ENABLE_TREMBL_API_MAPPING = _env_bool("ENABLE_TREMBL_API_MAPPING", "1")
TREMBL_API_CACHE_PATH = Path(
    os.environ.get("TREMBL_API_CACHE_PATH", str(CACHE_ROOT / "trembl_accession_maps.json"))
)
TREMBL_API_TIMEOUT_SECONDS = _env_int("TREMBL_API_TIMEOUT_SECONDS", 12)
TREMBL_API_BATCH_SIZE = _env_int("TREMBL_API_BATCH_SIZE", 25)
TREMBL_DOWNLOAD_FASTA_URL = os.environ.get(
    "TREMBL_DOWNLOAD_FASTA_URL",
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.fasta.gz",
)
TREMBL_DOWNLOAD_DAT_URL = os.environ.get(
    "TREMBL_DOWNLOAD_DAT_URL",
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.dat.gz",
)
BLAST_RERUN_EVALUE = os.environ.get("BLAST_RERUN_EVALUE", "1e-3")
BLAST_RERUN_MIN_QCOV = _env_float("BLAST_RERUN_MIN_QCOV", 40.0)
BLAST_RERUN_MIN_PIDENT_FOR_EVIDENCE = _env_float(
    "BLAST_RERUN_MIN_PIDENT_FOR_EVIDENCE", 35.0
)
BLAST_RERUN_MAX_TARGET_SEQS = _env_int("BLAST_RERUN_MAX_TARGET_SEQS", 50)
BLAST_RERUN_TIMEOUT_SECONDS = _env_int("BLAST_RERUN_TIMEOUT_SECONDS", 300)

LOCAL_FOLDSEEK_BIN = STORAGE_ROOT / "tools" / "foldseek" / "bin" / "foldseek"
FOLDSEEK_BIN = os.environ.get(
    "FOLDSEEK_BIN", str(LOCAL_FOLDSEEK_BIN) if LOCAL_FOLDSEEK_BIN.exists() else "foldseek"
)
DEMO_FOLDSEEK_DB_PATH = REFERENCE_DIR / "foldseek_db" / "afdb_swissprot"
FOLDSEEK_DB_PATH = Path(
    os.environ.get("FOLDSEEK_DB_PATH", str(DEMO_FOLDSEEK_DB_PATH))
)
FOLDSEEK_DB_LABEL = os.environ.get(
    "FOLDSEEK_DB_LABEL",
    "demo" if FOLDSEEK_DB_PATH == DEMO_FOLDSEEK_DB_PATH else "production",
)
FOLDSEEK_PDB_DIR = os.environ.get("FOLDSEEK_PDB_DIR", "")
FOLDSEEK_RERUN_MAX_TARGET_SEQS = _env_int("FOLDSEEK_RERUN_MAX_TARGET_SEQS", 50)
FOLDSEEK_RERUN_MIN_BITS_FOR_EVIDENCE = _env_float(
    "FOLDSEEK_RERUN_MIN_BITS_FOR_EVIDENCE", 80.0
)
FOLDSEEK_RERUN_MIN_QTMSCORE_FOR_EVIDENCE = _env_float(
    "FOLDSEEK_RERUN_MIN_QTMSCORE_FOR_EVIDENCE", 0.5
)
FOLDSEEK_RERUN_MIN_TTMSCORE_FOR_EVIDENCE = _env_float(
    "FOLDSEEK_RERUN_MIN_TTMSCORE_FOR_EVIDENCE", 0.5
)
FOLDSEEK_RERUN_TIMEOUT_SECONDS = _env_int("FOLDSEEK_RERUN_TIMEOUT_SECONDS", 600)

INTERPROSCAN_BIN = os.environ.get("INTERPROSCAN_BIN", "interproscan.sh")
INTERPROSCAN_TIMEOUT_SECONDS = _env_int("INTERPROSCAN_TIMEOUT_SECONDS", 900)
HMMSEARCH_BIN = os.environ.get("HMMSEARCH_BIN", "hmmsearch")
PFAM_HMM_PATH = Path(os.environ.get("PFAM_HMM_PATH", ""))
PFAM_SCAN_TIMEOUT_SECONDS = _env_int("PFAM_SCAN_TIMEOUT_SECONDS", 600)
PROSITE_PATTERNS_PATH = Path(os.environ.get("PROSITE_PATTERNS_PATH", ""))

DIAMOND_BIN = os.environ.get("DIAMOND_BIN", "diamond")
DIAMOND_DB_PATH = Path(os.environ.get("DIAMOND_DB_PATH", ""))
DIAMOND_DB_LABEL = os.environ.get(
    "DIAMOND_DB_LABEL",
    "not_configured" if str(DIAMOND_DB_PATH) in {"", "."} else "production",
)
DIAMOND_RERUN_EVALUE = os.environ.get("DIAMOND_RERUN_EVALUE", "1e-3")
DIAMOND_RERUN_MIN_QCOV = _env_float("DIAMOND_RERUN_MIN_QCOV", 30.0)
DIAMOND_RERUN_MIN_PIDENT = _env_float("DIAMOND_RERUN_MIN_PIDENT", 25.0)
DIAMOND_RERUN_MAX_TARGET_SEQS = _env_int("DIAMOND_RERUN_MAX_TARGET_SEQS", 100)
DIAMOND_RERUN_TIMEOUT_SECONDS = _env_int("DIAMOND_RERUN_TIMEOUT_SECONDS", 300)

KOFAMSCAN_BIN = os.environ.get("KOFAMSCAN_BIN", "exec_annotation")
KOFAM_PROFILE_DIR = Path(os.environ.get("KOFAM_PROFILE_DIR", ""))
KOFAM_KO_LIST_PATH = Path(os.environ.get("KOFAM_KO_LIST_PATH", ""))
KOFAMSCAN_TIMEOUT_SECONDS = _env_int("KOFAMSCAN_TIMEOUT_SECONDS", 900)

FOLDDISCO_BIN = os.environ.get("FOLDDISCO_BIN", "folddisco")
FOLDDISCO_INDEX_PATH = Path(os.environ.get("FOLDDISCO_INDEX_PATH", ""))
FOLDDISCO_TIMEOUT_SECONDS = _env_int("FOLDDISCO_TIMEOUT_SECONDS", 600)
FOLDDISCO_TOP_N = _env_int("FOLDDISCO_TOP_N", 50)

ALLOWED_LITERATURE_DOMAINS = [
    item.strip()
    for item in os.environ.get(
        "ALLOWED_LITERATURE_DOMAINS", ",".join(DEFAULT_ALLOWED_LITERATURE_DOMAINS)
    ).split(",")
    if item.strip()
]

TOOL_LABELS = {
    "blast": "BLAST",
    "foldseek": "Foldseek",
    "deepgose": "DeepGO-SE",
    "proteinfer": "ProteInfer",
    "protrek": "ProTrek",
    "clean": "CLEAN",
}

TOOL_FILE_FIELDS = {
    "blast": "blast_file",
    "foldseek": "foldseek_file",
    "deepgose": "deepgose_file",
    "proteinfer": "proteinfer_file",
    "protrek": "protrek_file",
    "clean": "clean_file",
}

RAW_TOOL_FILENAMES = {
    "blast": "blast_hits_filtered.tsv",
    "foldseek": "foldseek_hits_filtered.tsv",
    "deepgose": "deepgose_predictions.tsv",
    "proteinfer": "proteinfer_predictions.tsv",
    "protrek": "protrek_output_annotated.tsv",
    "clean": "clean_predictions.csv",
}
