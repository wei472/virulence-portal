import os
import re
import csv
import json
import io
from io import StringIO
from flask import Flask, request, jsonify, send_file, render_template
from Bio import SeqIO
from config import *
from runners import *

app = Flask(__name__, template_folder='templates', static_folder='static')

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/api/search', methods=['POST'])
def search():
    data = request.get_json()
    if not data:
        return jsonify({'error': 'No data provided'}), 400
    
    sequence = data.get('sequence', '').strip()
    algorithm = data.get('algorithm', 'blast').lower()
    seq_type = data.get('seq_type', 'auto').lower()
    
    if not sequence:
        return jsonify({'error': 'No sequence provided'}), 400
    if algorithm not in ['blast', 'hmmer']:
        return jsonify({'error': 'Algorithm must be blast or hmmer'}), 400
    
    if seq_type == 'auto':
        seq_type = detect_sequence_type(sequence)
    if seq_type not in ['protein', 'nucleotide']:
        return jsonify({'error': 'Invalid sequence type'}), 400
    
    cleaned = clean_sequence(sequence, seq_type)
    if not cleaned:
        return jsonify({'error': 'Invalid sequence characters'}), 400
    
    max_len = MAX_SEQ_LENGTH_NUCLEOTIDE if seq_type == 'nucleotide' else MAX_SEQ_LENGTH_PROTEIN
    if len(cleaned) > max_len:
        return jsonify({'error': f'Sequence too long (max {max_len})'}), 400
    
    job_id, query_file = save_query_sequence(cleaned, seq_type)
    
    if algorithm == 'blast':
        results = run_blast(query_file, seq_type, job_id)
    else:
        results = run_hmmer(query_file, seq_type, job_id)
    
    for f in [query_file, query_file.replace('.fa', '_translated.fa')]:
        try:
            if os.path.exists(f): os.remove(f)
        except: pass
    
    if isinstance(results, dict) and 'error' in results:
        return jsonify(results), 500
    
    result_data = {
        'job_id': job_id,
        'algorithm': algorithm,
        'seq_type': seq_type,
        'total_hits': len(results),
        'results': results
    }
    result_json_path = os.path.join(RESULTS_DIR, f"{job_id}_results.json")
    with open(result_json_path, 'w') as f:
        json.dump(result_data, f, indent=2)
    
    return jsonify(result_data)

@app.route('/api/download/results')
def download_results():
    job_id = request.args.get('job_id', '')
    fmt = request.args.get('format', 'csv').lower()
    
    if not job_id or not re.match(r'^[a-f0-9\-]+$', job_id):
        return jsonify({'error': 'Invalid job ID'}), 400
    
    result_json_path = os.path.join(RESULTS_DIR, f"{job_id}_results.json")
    if not os.path.exists(result_json_path):
        return jsonify({'error': 'Results expired or not found'}), 404
    
    with open(result_json_path) as f:
        data = json.load(f)
    
    results = data.get('results', [])
    algorithm = data.get('algorithm', 'blast')
    
    output = StringIO()
    writer = csv.writer(output, delimiter=',' if fmt == 'csv' else '\t')
    
    if algorithm == 'blast':
        writer.writerow(['Gene_Name', 'Protein_Name', 'Organism', 'Sequence', 
                       'Bit_Score', 'E_value', 'Identity_pct', 'Query_Coverage', 'Alignment_Length'])
        for r in results:
            writer.writerow([
                r.get('gene_name', ''), r.get('protein_name', ''), r.get('organism', ''),
                r.get('sequence', ''), r.get('bit_score', ''), r.get('evalue', ''),
                r.get('identity_pct', ''), r.get('query_coverage', ''), r.get('alignment_length', '')
            ])
    else:
        writer.writerow(['Gene_Name', 'Protein_Name', 'Organism', 'Sequence',
                       'Bit_Score', 'E_value', 'cE_value', 'iE_value'])
        for r in results:
            writer.writerow([
                r.get('gene_name', ''), r.get('protein_name', ''), r.get('organism', ''),
                r.get('sequence', ''), r.get('bit_score', ''), r.get('evalue', ''),
                r.get('c_evalue', ''), r.get('i_evalue', '')
            ])
    
    # Convert StringIO to BytesIO for send_file
    bytes_output = io.BytesIO(output.getvalue().encode('utf-8'))
    output.close()
    
    mime = 'text/csv' if fmt == 'csv' else 'text/tab-separated-values'
    ext = 'csv' if fmt == 'csv' else 'tsv'
    
    return send_file(
        bytes_output,
        mimetype=mime,
        as_attachment=True,
        download_name=f'VirulenceDB_results_{job_id}.{ext}'
    )

@app.route('/api/download/db')
def download_db():
    if os.path.exists(DB_DOWNLOAD_PATH):
        return send_file(DB_DOWNLOAD_PATH, as_attachment=True,
                         download_name='Protein_virulence.fasta')
    return jsonify({'error': 'Database not found'}), 404

def detect_sequence_type(sequence):
    seq = re.sub(r'\s+', '', sequence).upper()
    if seq.startswith('>'):
        try:
            records = list(SeqIO.parse(StringIO(sequence), 'fasta'))
            if records: seq = str(records[0].seq).upper()
        except: pass
    nuc_chars = set('ATCGUN')
    prot_chars = set('ACDEFGHIKLMNPQRSTVWY')
    seq_chars = set(seq)
    if seq_chars.issubset(nuc_chars): return 'nucleotide'
    if seq_chars.issubset(prot_chars.union(set('X'))): return 'protein'
    return 'nucleotide' if len(seq_chars.intersection(nuc_chars))/len(seq_chars) > 0.8 else 'protein'

def clean_sequence(sequence, seq_type):
    if sequence.startswith('>'):
        try:
            records = list(SeqIO.parse(StringIO(sequence), 'fasta'))
            seq = str(records[0].seq) if records else None
        except: return None
    else:
        seq = re.sub(r'\s+', '', sequence)
    if not seq: return None
    seq = seq.upper()
    valid = set('ATCGUN') if seq_type == 'nucleotide' else set('ACDEFGHIKLMNPQRSTVWYX')
    return seq if set(seq).issubset(valid) else None

if __name__ == '__main__':
    app.run(host='0.0.0.0', port=5000, debug=False)
