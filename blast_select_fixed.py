#!/usr/bin/env python3
"""Prepare a dereplicated, taxonomy-labeled DNA FASTA using local cpnDB BLAST.

Example: python3 blast_select.py input.fasta --db ./cpnDB --taxonomy metadata.csv --outdir results
Requires Python >=3.9, Biopython, blastn, and blastdbcmd.
Keeps the top 10 hits plus 20 random hits from the LOWEST-scoring 25% of
returned significant hits (E <= 0.001). Default returned-hit cap: 500.
Full cpnDB reference sequences are used; no remote requests are made.
MAFFT, Conda activation, and IQ-TREE are handled by run_hsp60.sh.
"""
import argparse
import csv
import hashlib
import math
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError:
    sys.exit('Install Biopython: python3 -m pip install biopython')


def read_fasta(path):
    # A valid FASTA starts with a > header, rather than plain sequence text.
    with path.open() as handle:
        first = next((line.strip() for line in handle if line.strip()), '')
    if not first.startswith('>'):
        raise ValueError(f'Expected a FASTA header beginning with >: {path}')
    records = list(SeqIO.parse(str(path), 'fasta'))
    if not records or any(not r.seq for r in records):
        raise ValueError(f'Empty FASTA or empty sequence: {path}')
    # This workflow accepts unaligned nucleotide sequences, including IUPAC ambiguity.
    allowed = set('ACGTRYSWKMBDHVN')
    identifiers = set()
    for record in records:
        if record.id in identifiers:
            raise ValueError(f'Duplicate query header ID: {record.id}')
        identifiers.add(record.id)
        sequence = str(record.seq).upper()
        if set(sequence) - allowed:
            raise ValueError(f'{record.id}: expected unaligned DNA; invalid bases: {set(sequence)-allowed}')
        record.seq = Seq(sequence)
    return records


def parse_hits(path, cutoff):
    """Collapse multiple HSPs/accessions before ranking; ties use E then accession."""
    hits = {}
    with Path(path).open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t', 6)
            if len(fields) != 7:
                raise ValueError(f'Malformed BLAST result: {line[:120]}')
            acc, bits, evalue, start, end, coverage, title = fields
            hit = dict(accession=acc, bitscore=float(bits), evalue=float(evalue),
                       start=int(start), end=int(end), coverage=float(coverage), title=title)
            # Skip weak hits; Python's continue is like next in an R loop.
            if hit['evalue'] > cutoff:
                continue
            old = hits.get(acc)
            if old is None or (-hit['bitscore'], hit['evalue']) < (-old['bitscore'], old['evalue']):
                hits[acc] = hit
    return sorted(hits.values(), key=lambda h: (-h['bitscore'], h['evalue'], h['accession']))


def select_hits(hits, rng):
    # parse_hits returns highest scores first; [:10] takes the first ten.
    top = hits[:10]
    # Rank-based quartile: round up for sizes not divisible by four.
    low = sorted(hits, key=lambda h: (h['bitscore'], h['evalue'], h['accession']))[:math.ceil(len(hits)/4)]
    excluded = {h['accession'] for h in top}
    pool = [h for h in low if h['accession'] not in excluded]
    # Sample without replacement and never reuse one of the top-ten hits.
    sampled = rng.sample(pool, min(20, len(pool)))
    return top, sampled, len(low), len(pool)


def load_database(args):
    """Read local database sequences once; support databases without -parse_seqids."""
    # %t includes the original FASTA header, where unparsed cpnDB IDs live.
    result = subprocess.run(
        ['blastdbcmd', '-db', args.db, '-dbtype',
         'nucl',
         '-entry', 'all', '-outfmt', '%i\t%a\t%o\t%s\t%t'],
        check=True, capture_output=True, text=True)
    references = {}
    for line in result.stdout.splitlines():
        identifier, accession, ordinal, sequence, title = line.split('\t', 4)
        # BLAST may print b27331 while blastdbcmd prints lcl|b27331.
        # Keep both forms; only strip the explicit local-ID prefix.
        keys = {identifier, accession, f'gnl|BL_ORD_ID|{ordinal}'}
        # Only ordinal-ID databases keep the original FASTA ID in the title.
        if identifier.startswith('gnl|BL_ORD_ID|'):
            original_id = title.split(maxsplit=1)[0] if title.strip() else identifier
        elif identifier.startswith('lcl|'):
            original_id = identifier[4:]
        else:
            # For parsed GenBank/RefSeq IDs, retain the accession version.
            match = re.fullmatch(r'(?:gb|emb|dbj|ref)\|([^|]+)\|[^|]*', identifier)
            original_id = match.group(1) if match else accession
        keys.add(original_id)
        entry = (sequence.upper(), original_id)
        for key in keys:
            if key in references and references[key] != entry:
                raise ValueError(f'Ambiguous database identifier: {key}')
            references[key] = entry
    if not references:
        raise ValueError('The local BLAST database contains no sequences')
    return references


def fetch_hit(hit, references):
    """Retrieve the full selected sequence and its taxonomy lookup ID."""
    identifier = hit['accession']  # Historical field name; contains subject ID.
    if identifier not in references:
        raise ValueError(f'Cannot retrieve subject ID from local database: {identifier}')
    return references[identifier]


def dereplicate(source, destination):
    seen = set()
    before = after = 0
    with Path(destination).open('w') as output:
        for record in SeqIO.parse(str(source), 'fasta'):
            before += 1
            # Exact identity, ignoring case and FASTA line wrapping. First wins.
            sequence = str(record.seq).upper()
            key = hashlib.sha256(sequence.encode('ascii')).digest()
            if key not in seen:
                seen.add(key)
                record.seq = Seq(sequence)
                SeqIO.write(record, output, 'fasta')
                after += 1
    return before, after


TAXONOMY_FIELDS = ['genus', 'species', 'subsp_strain', 'id_original', 'taxid', 'seq_accession']


def read_taxonomy(path):
    """Build a lookup keyed by cpnDB_id (similar to an R named list)."""
    lookup = {}
    with path.open(newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle)
        required = {'cpnDB_id', *TAXONOMY_FIELDS}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Taxonomy CSV must contain: {sorted(required)}')
        for row in reader:
            # Extra cells indicate a malformed CSV row (for example an unquoted comma).
            if None in row or any(row.get(key) is None for key in required):
                raise ValueError(f'Malformed CSV row near line {reader.line_num}')
            # Strip incidental whitespace, such as "Shewanella ".
            clean = {key: (row.get(key) or '').strip() for key in required}
            identifier = clean['cpnDB_id']
            if not identifier:
                continue
            if identifier in lookup and lookup[identifier] != clean:
                raise ValueError(f'Conflicting taxonomy rows for {identifier}')
            lookup[identifier] = clean
    if not lookup:
        raise ValueError('Taxonomy CSV contains no reference rows')
    return lookup


def label_token(value):
    # Avoid spaces and Newick punctuation so the complete label survives tools.
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', value).strip('_')


def hit_label(query_number, group, hit, metadata):
    """Keep selection provenance first, then append readable taxonomy."""
    reference_id = (metadata or {}).get('cpnDB_id') or hit['accession']
    parts = [f'q{query_number}', group, label_token(reference_id)]
    if metadata:
        name = label_token(' '.join(metadata.get(k, '') for k in ['genus', 'species']))
        if name:
            parts.append(name)
        # Use the strain field when present; otherwise use the original isolate ID.
        strain = metadata.get('subsp_strain') or metadata.get('id_original')
        if strain:
            parts.append('strain_' + label_token(strain))
        for field, prefix in [('taxid', 'taxid_'), ('seq_accession', 'acc_')]:
            if metadata.get(field):
                parts.append(prefix + label_token(metadata[field]))
    else:
        parts.append('taxonomy_unavailable')
    return '|'.join(parts)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('fasta', type=Path, help='Argument 1: input FASTA')
    p.add_argument('--db', default='cpnDB', help='Local formatted database prefix (default: cpnDB)')
    p.add_argument('--taxonomy', type=Path, required=True, help='cpnDB CSV lookup table; adds taxonomy to FASTA/tree tip labels')
    p.add_argument('--outgroup', type=Path, help='One DNA sequence to append after dereplication')
    p.add_argument('--max-hits', type=int, default=500, help='Returned hit limit per query (default 500)')
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--threads', type=int, default=4, help='Local BLAST threads')
    p.add_argument('--outdir', type=Path, default=Path('tree_workflow'))
    args = p.parse_args()
    if args.max_hits < 1 or args.threads < 1:
        p.error('--max-hits and --threads must be positive')
    for tool in ['blastn', 'blastdbcmd']:
        if shutil.which(tool) is None:
            p.error(f'{tool} not found on PATH')
    queries = read_fasta(args.fasta)
    # Validate the outgroup before BLAST; it is not searched or randomly sampled.
    outgroup = None
    if args.outgroup:
        outgroups = read_fasta(args.outgroup)
        if len(outgroups) != 1:
            p.error('--outgroup must contain exactly one DNA sequence')
        outgroup = outgroups[0]
    taxonomy = read_taxonomy(args.taxonomy)
    # Validate the database and cache references before creating output files.
    references = load_database(args)
    # A fresh directory avoids overwriting results or mixing incompatible runs.
    args.outdir.mkdir(parents=True, exist_ok=False)
    work = args.outdir / 'blast_results'
    work.mkdir()
    rng = random.Random(args.seed)
    raw = args.outdir / 'TreeSequences.fasta'
    dedup = args.outdir / 'TreeSequences_dereplicated.fasta'
    report = args.outdir / 'Seqtracking.txt'
    raw.touch()
    try:
        with raw.open('w') as output, report.open('w', buffering=1) as log, (args.outdir / 'SelectedHits.tsv').open('w', newline='') as table:
            log.write(f'Program: blastn\nDatabase: {args.db}\nE-value cutoff: 0.001\nSeed: {args.seed}\nReturned-hit cap: {args.max_hits}\n')
            log.write('Quartile: lowest-scoring ceil(N/4) unique significant subject IDs; ties broken by E-value then accession.\n')
            log.write('Sequences: full database records\n')
            writer = csv.writer(table, delimiter='\t')
            writer.writerow(['query', 'group', 'subject_id', 'bitscore', 'evalue', 'subject_start', 'subject_end', 'query_coverage_percent', 'title', 'tip_label'] + TAXONOMY_FIELDS)
            for i, query in enumerate(queries, 1):
                print(f'[{i}/{len(queries)}] BLAST: {query.id}', flush=True)
                queryfile = work / f'query_{i:05d}.fasta'
                results = work / f'query_{i:05d}.tsv'
                SeqIO.write(query, str(queryfile), 'fasta')
                cmd = ['blastn', '-query', str(queryfile), '-db', args.db,
                       '-num_threads', str(args.threads),
                       '-evalue', '0.001', '-max_target_seqs', str(args.max_hits),
                       '-outfmt', '6 sseqid bitscore evalue sstart send qcovhsp stitle', '-out', str(results)]
                # Use standard nucleotide BLAST for these hsp60 amplicons.
                cmd += ['-task', 'blastn']
                subprocess.run(cmd, check=True)
                hits = parse_hits(results, 0.001)
                top, sampled, quartile_size, pool_size = select_hits(hits, rng)
                qrecord = SeqRecord(query.seq, id=f'query_{i}|{label_token(query.id)}', description=query.description)
                SeqIO.write(qrecord, output, 'fasta')
                for group, selected in [('top10', top), ('random_low25', sampled)]:
                    for hit in selected:
                        sequence, original_id = fetch_hit(hit, references)
                        metadata = taxonomy.get(original_id) or taxonomy.get(hit['accession'])
                        label = hit_label(i, group, hit, metadata)
                        if args.taxonomy and not metadata:
                            log.write(f'TAXONOMY MISSING: {hit["accession"]}\n')
                        record = SeqRecord(Seq(sequence), id=label, description=hit['title'])
                        SeqIO.write(record, output, 'fasta')
                        writer.writerow([query.id, group, hit['accession'], hit['bitscore'], hit['evalue'], hit['start'], hit['end'], hit['coverage'], hit['title'], label] + [(metadata or {}).get(k, '') for k in TAXONOMY_FIELDS])
                output.flush()
                log.write(f'Query {i}: {query.id}\teligible={len(hits)}\tlow25={quartile_size}\trandom_pool={pool_size}\ttop={len(top)}\trandom={len(sampled)}\tappended={1+len(top)+len(sampled)}\n')
                if len(top) < 10 or len(sampled) < 20:
                    log.write('SHORTFALL: fewer eligible hits than requested; no replacement or sampling outside lowest quartile.\n')
                if len(hits) >= args.max_hits:
                    log.write('HIT CAP REACHED: quartile describes returned results only; consider increasing --max-hits.\n')
        before, after = dereplicate(raw, dedup)
        # Count FASTA header lines (the > symbols) for the requested report.
        with raw.open() as f:
            assert sum(line.startswith('>') for line in f) == before
        with dedup.open() as f:
            assert sum(line.startswith('>') for line in f) == after
        with report.open('a') as log:
            log.write(f'\nBefore dereplication: {before}\nAfter dereplication: {after}\nSequences lost: {before-after}\n')
            log.write('Deduplication: exact sequence identity, case-insensitive; first occurrence retained.\n')
        if outgroup is not None:
            # Append after deduplication so the outgroup is explicitly retained.
            # A separate prefix makes its tree-tip label easy to recognize.
            outgroup.id = 'outgroup|' + label_token(outgroup.id)
            with dedup.open('a') as output:
                SeqIO.write(outgroup, output, 'fasta')
            with report.open('a') as log:
                log.write(f'Outgroup appended after dereplication: {outgroup.id}\n')
                log.write(f'Final records including outgroup: {after + 1}\n')
        print(f'Done: {before} records -> {after} unique; removed {before-after}; outgroup added={outgroup is not None}. Outputs: {args.outdir}')
    except Exception as exc:
        with report.open('a') as log:
            log.write(f'\nFAILED (outputs may be partial): {exc}\n')
        raise


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f'ERROR: {exc}')
