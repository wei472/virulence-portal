import os
import json
import subprocess
import uuid
from Bio import SeqIO
from Bio.Seq import Seq
from config import *

with open(METADATA_JSON) as f:
    METADATA = json.load(f)

def save_query_sequence(seq, seq_type):
    job_id = str(uuid.uuid4())[:8]
    query_file = os.path.join(UPLOADS_DIR, f"{job_id}.fa")
    with open(query_file, 'w') as f:
        f.write(f">query_{job_id}\n{seq}\n")
    return job_id, query_file

def translate_nucleotide(seq_str):
    seq = Seq(seq_str.upper().replace('U', 'T'))
    orfs = []
    for strand, nuc in [(+1, seq), (-1, seq.reverse_complement())]:
        for frame in range(3):
            trans = str(nuc[frame:].translate(to_stop=False))
            for orf in trans.split('*'):
                if len(orf) >= 10:
                    orfs.append((len(orf), orf))
    if orfs:
        orfs.sort(reverse=True)
        return orfs[0][1]
    return None

def run_blast(query_file, seq_type, job_id):
    out_file = os.path.join(RESULTS_DIR, f"{job_id}_blast.txt")
    binary = 'blastx' if seq_type == 'nucleotide' else 'blastp'
    cmd = [
        os.path.join(BLAST_BIN, binary),
        '-query', query_file, '-db', BLAST_DB,
        '-outfmt', '6 qseqid sseqid pident length qcovs evalue bitscore',
        '-evalue', str(EVALUE_CUTOFF),
        '-max_target_seqs', str(MAX_RESULTS),
        '-out', out_file
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=JOB_TIMEOUT)
        if result.returncode != 0:
            return {'error': f"BLAST error: {result.stderr}"}
    except Exception as e:
        return {'error': f"BLAST failed: {str(e)}"}
    return parse_blast_output(out_file)

def parse_blast_output(out_file):
    results = []
    seen = {}
    if not os.path.exists(out_file) or os.path.getsize(out_file) == 0:
        return results
    with open(out_file) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 7:
                continue
            sid = parts[1]
            bit_score = float(parts[6])
            if sid in seen and seen[sid]['bit_score'] >= bit_score:
                continue
            meta = METADATA.get(sid, {})
            hit = {
                'gene_name': meta.get('gene_name', sid),
                'protein_name': meta.get('protein_name', 'Unknown'),
                'organism': meta.get('organism', 'Unknown'),
                'sequence': meta.get('sequence', ''),
                'subject_id': sid,
                'identity_pct': round(float(parts[2]), 2),
                'alignment_length': int(parts[3]),
                'query_coverage': round(float(parts[4]), 2),
                'evalue': float(parts[5]),
                'bit_score': round(bit_score, 2)
            }
            seen[sid] = hit
    return list(seen.values())

def run_hmmer(query_file, seq_type, job_id):
    domtblout = os.path.join(RESULTS_DIR, f"{job_id}_hmmer.dom")
    actual_query = query_file
    
    if seq_type == 'nucleotide':
        records = list(SeqIO.parse(query_file, 'fasta'))
        prot = translate_nucleotide(str(records[0].seq)) if records else None
        if not prot:
            return {'error': "Could not translate nucleotide sequence"}
        actual_query = os.path.join(UPLOADS_DIR, f"{job_id}_translated.fa")
        with open(actual_query, 'w') as f:
            f.write(f">query_{job_id}_translated\n{prot}\n")
    
    cmd = [
        os.path.join(HMMER_BIN, 'phmmer'),
        '--domtblout', domtblout, '-E', str(EVALUE_CUTOFF),
        '--noali', '--notextw', actual_query, HMMER_DB
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=JOB_TIMEOUT)
        if result.returncode != 0 and 'Error' in result.stderr:
            return {'error': f"HMMER error: {result.stderr}"}
    except Exception as e:
        return {'error': f"HMMER failed: {str(e)}"}
    return parse_hmmer_domtblout(domtblout)

def parse_hmmer_domtblout(domtblout_file):
    results = []
    seen = {}
    if not os.path.exists(domtblout_file) or os.path.getsize(domtblout_file) == 0:
        return results
    with open(domtblout_file) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 16:
                continue
            target = parts[0]
            # domtblout columns (0-indexed):
            # 0=target, 1=tacc, 2=tlen, 3=qname, 4=qacc, 5=qlen,
            # 6=full_seq_Evalue, 7=full_seq_score, 8=bias,
            # 9=#, 10=of, 11=c-Evalue, 12=i-Evalue, 13=domain_score, 14=domain_bias
            try:
                evalue = float(parts[6])
                bit_score = float(parts[7])
                c_evalue = float(parts[11])
                i_evalue = float(parts[12])
            except (ValueError, IndexError):
                continue
            if target in seen and seen[target]['bit_score'] >= bit_score:
                continue
            meta = METADATA.get(target, {})
            hit = {
                'gene_name': meta.get('gene_name', target),
                'protein_name': meta.get('protein_name', 'Unknown'),
                'organism': meta.get('organism', 'Unknown'),
                'sequence': meta.get('sequence', ''),
                'target': target,
                'evalue': evalue,
                'bit_score': round(bit_score, 2),
                'c_evalue': c_evalue,
                'i_evalue': i_evalue
            }
            seen[target] = hit
    return list(seen.values())
