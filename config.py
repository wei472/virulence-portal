import os

BASE_DIR = "/root/autodl-tmp/virulence_portal"
DB_DIR = os.path.join(BASE_DIR, "db")
RESULTS_DIR = os.path.join(BASE_DIR, "results")
UPLOADS_DIR = os.path.join(BASE_DIR, "uploads")

BLAST_DB = os.path.join(DB_DIR, "virulence_prot_db")
HMMER_DB = "/root/autodl-tmp/Protein_virulence.fasta"
METADATA_JSON = os.path.join(DB_DIR, "virulence_metadata.json")
DB_DOWNLOAD_PATH = "/root/autodl-tmp/Protein_virulence.fasta"

BLAST_BIN = "/root/tools/ncbi-blast-2.17.0+/bin"
HMMER_BIN = "/root/tools/hmmer/bin"

MAX_RESULTS = 50
EVALUE_CUTOFF = 0.001
MAX_SEQ_LENGTH_PROTEIN = 50000
MAX_SEQ_LENGTH_NUCLEOTIDE = 100000
JOB_TIMEOUT = 300
