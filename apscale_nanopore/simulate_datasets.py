# Simulate Nanopore amplicon datasets of different qualities with Badread, to test the accuracy of APSCALE-Nanopore.
# Also available in the APSCALE-Nanopore GUI (page "Simulation").
#
# All qualities are written into ONE APSCALE-Nanopore project and processed in one go: each sample exists once per quality
# (e.g. "Sample_1_good" and "Sample_1_bad") with its own tags, and each quality gets its own raw data file.
#
# Step 1: create the input table from a FASTA file
#   python -m apscale_nanopore.simulate_datasets template -fasta species.fasta -o samples.xlsx -n_samples 6 -fwd PRIMER -rev PRIMER
#   python -m apscale_nanopore.simulate_datasets template -fasta species.fasta -o samples.xlsx -n_samples 6 -fwd PRIMER -rev PRIMER -unique -qualities good,bad
#
#   species.fasta: barcode sequences, the region BETWEEN the primers (without primers and tags). Headers as exported by TTT:
#                  ">HASH;Lowest_taxon" (e.g. >1cd33a57...;Anguilla_anguilla) or ">HASH;Phylum;...;Species" (the last taxon is used).
#                  A species can have several sequences (ESVs). Headers without a hash (e.g. ">Anguilla_anguilla") get the
#                  SHA3-256 hash of the sequence, as in APSCALE.
#   samples.xlsx has two sheets:
#     "Samples":   one row per sample and quality, with random tags (can be edited) and the primers.
#                  Same columns as the "Demultiplexing" sheet of APSCALE-Nanopore, plus "Quality" and "Sample".
#     "Community": one row per sequence (Hash, Taxon), one column per sample: the number of reads in the sample (0 = absent).
#                  The same community is used for all qualities, so only the read quality differs.
#                  It is filled with an example: edit it to decide exactly which species are in which sample.
#                  Example communities: random (each sequence with a chance of -presence in each sample), or
#                  unique samples (-unique: each sequence in exactly one sample, to test tag jumping).
#                  The hashes are the same as in the APSCALE-Nanopore read table, so the results can be compared by hash.
#
# Step 2: simulate the reads into an APSCALE-Nanopore project (create it first, e.g. with "apscale_nanopore create")
#   python -m apscale_nanopore.simulate_datasets simulate -fasta species.fasta -samples samples.xlsx -p PATH/TO/My_project_apscale_nanopore
#   python -m apscale_nanopore.simulate_datasets simulate -fasta species.fasta -samples samples.xlsx -p PATH/TO/My_project_apscale_nanopore -tag_jumps 0.5
#
#   Output in the project:
#     1_raw_data/data/<project>_sim_<quality>.fastq.gz   simulated raw data (one file per quality, not demultiplexed)
#     <project>_settings.xlsx                            the sheet "Demultiplexing" is replaced by the simulated samples
#     ground_truth/                                      the true composition and the origin of every simulated read
#
#   Tag jumps (-tag_jumps, in % of the reads, default 0): reads that get the tags of another sample of the same quality
#   (e.g. by tag switching during library preparation). They are marked as "tag_jump" in the ground truth.
#
# Requires Badread (https://github.com/rrwick/Badread), e.g.: conda install -c conda-forge -c bioconda badread

import argparse
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

# =====================
# === QUALITY SETTINGS (Badread options) ===
# =====================
# Based on the examples of the Badread README.
# identity: "mean,max,stdev" (in %) or "mean,stdev" (as Q-score, e.g. 20,3 = Q20)
qualities = {
    'very_good': {'identity': '30,3',       'error_model': 'nanopore2023', 'qscore_model': 'nanopore2023',
                  'glitches': '0,0,0',        'junk_reads': 0,   'random_reads': 0,   'chimeras': 0},   # ~Q30 (e.g. R10.4.1 duplex)
    'good':      {'identity': '20,3',       'error_model': 'nanopore2023', 'qscore_model': 'nanopore2023',
                  'glitches': '10000,10,10',  'junk_reads': 0.1, 'random_reads': 0.1, 'chimeras': 0.1}, # ~Q20 (R10.4.1, sup basecalling)
    'moderate':  {'identity': '95,99,2.5',  'error_model': 'nanopore2023', 'qscore_model': 'nanopore2023',
                  'glitches': '10000,25,25',  'junk_reads': 1,   'random_reads': 1,   'chimeras': 1},   # Badread default (mediocre R10.4.1)
    'bad':       {'identity': '90,98,5',    'error_model': 'nanopore2020', 'qscore_model': 'nanopore2020',
                  'glitches': '5000,50,50',   'junk_reads': 2,   'random_reads': 2,   'chimeras': 3},   # older R9.4.1 chemistry
    'very_bad':  {'identity': '80,90,6',    'error_model': 'nanopore2020', 'qscore_model': 'nanopore2020',
                  'glitches': '1000,100,100', 'junk_reads': 5,   'random_reads': 5,   'chimeras': 10},  # Badread "very bad reads"
}

sample_columns = ['Forward index 5-3', 'Forward primer 5-3', 'Reverse index 5-3', 'Reverse primer 5-3', 'ID', 'Minimum length', 'Maximum length']

iupac = {'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC',
         'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT', 'I': 'ACGT'}

# Errors are raised as ValueError: the command line prints them, the GUI shows them

def reverse_complement(seq):
    return seq[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))

def resolve_primer(primer):
    # Degenerate primers: each amplicon gets one random variant (as one primer molecule in the PCR)
    return ''.join(random.choice(iupac[base]) for base in primer.upper())

def read_fasta(fasta_file):
    # Returns {hash: (taxon, sequence)}. fasta_file: a path or an open text file (e.g. an upload in the GUI)
    # Headers: "HASH;Lowest_taxon", "HASH;Phylum;...;Species" (as exported by TTT) or only a name ("Anguilla_anguilla")
    sequences = {}
    for record in SeqIO.parse(fasta_file, 'fasta'):
        seq = str(record.seq).upper().replace('-', '').replace('U', 'T')
        fields = record.description.strip().split(';')
        if len(fields) > 1:
            hash_id = fields[0]
            taxa = [i for i in fields[1:] if i.strip() not in ['', 'NA']]
            taxon = taxa[-1].replace('_', ' ') if taxa else 'NA'
        else:
            hash_id = hashlib.sha3_256(seq.encode('ascii')).hexdigest() # the same hash as in APSCALE
            taxon = fields[0].replace('_', ' ')
        if hash_id in sequences:
            print(f'Warning: "{hash_id}" occurs more than once in the FASTA file, only the first sequence is used.')
            continue
        sequences[hash_id] = (taxon, seq)
    if sequences == {}:
        raise ValueError('No sequences were found in the FASTA file!')
    return sequences

def random_tags(n, length=24, min_distance=10):
    # Random tags with a balanced GC content that differ from each other at >= min_distance positions
    tags = []
    while len(tags) < n:
        tag = ''.join(random.choice('ACGT') for _ in range(length))
        gc = (tag.count('G') + tag.count('C')) / length
        if 0.4 <= gc <= 0.6 and all(sum(a != b for a, b in zip(tag, other)) >= min_distance for other in tags):
            tags.append(tag)
    return tags

########################################################################################################################
# Step 1: samples and community
def make_template(sequences, n_samples=4, fwd='', rev='', reads=10000, unique=False, presence=0.5, seed=1, selected_qualities=list(qualities)):
    # Returns the sheets "Samples" (tags and primers, one row per sample and quality) and "Community" (reads per sequence and sample)
    random.seed(seed)
    np.random.seed(seed)
    if fwd == '' or rev == '':
        raise ValueError('Please provide the forward and reverse primer.')
    if selected_qualities == []:
        raise ValueError('Please select at least one quality.')
    lengths = [len(seq) for taxon, seq in sequences.values()]
    sample_ids = [f'Sample_{i + 1}' for i in range(n_samples)]

    # Samples: each sample once per quality, each with its own random tags (forward and reverse)
    tags = random_tags(2 * n_samples * len(selected_qualities))
    rows = []
    for quality in selected_qualities:
        for sample_id in sample_ids:
            rows.append([quality, sample_id, tags.pop(), fwd, tags.pop(), rev, f'{sample_id}_{quality}', min(lengths) - 10, max(lengths) + 10])
    samples_df = pd.DataFrame(rows, columns=['Quality', 'Sample'] + sample_columns)

    # Which sequence is in which sample
    hashes = list(sequences)
    if unique:
        # Unique samples: each sequence is in exactly one sample (every detection in another sample is a tag jump)
        if len(hashes) < len(sample_ids):
            raise ValueError(f'Unique samples need at least as many sequences ({len(hashes)}) as samples ({len(sample_ids)}).')
        shuffled = random.sample(hashes, len(hashes))
        owner = {hash_id: sample_ids[i % len(sample_ids)] for i, hash_id in enumerate(shuffled)}
        present = {sample_id: np.array([owner[h] == sample_id for h in hashes]) for sample_id in sample_ids}
    else:
        # Random: each sequence with a chance of "presence" in each sample
        present = {sample_id: np.random.random(len(hashes)) < presence for sample_id in sample_ids}

    # Reads: uneven (log-normal), "reads" per sample
    community_df = pd.DataFrame({'Hash': hashes, 'Taxon': [sequences[h][0] for h in hashes]})
    for sample_id in sample_ids:
        weights = np.random.lognormal(mean=0, sigma=1, size=len(hashes)) * present[sample_id]
        if weights.sum() == 0:
            weights[random.randrange(len(hashes))] = 1
        community_df[sample_id] = np.round(weights / weights.sum() * reads).astype(int)
    return samples_df, community_df

def check_input(samples_df, community_df, sequences):
    # Checks the two tables and returns them (samples, community in long format: one row per sample and sequence with reads)
    samples_df = samples_df.fillna('').copy()
    for col in ['Quality', 'Sample'] + sample_columns[:5]:
        if col not in samples_df.columns:
            raise ValueError(f'The column "{col}" is missing in the sheet "Samples"!')
    samples_df = samples_df[samples_df['ID'].astype(str) != '']
    for col in ['Quality', 'Sample', 'ID']:
        samples_df[col] = samples_df[col].astype(str).str.strip()
    for col in ['Forward index 5-3', 'Reverse index 5-3']:
        samples_df[col] = samples_df[col].astype(str).str.strip().str.upper()

    # Tags: only A, C, G, T, and each sample needs its own combination of tags
    for _, row in samples_df.iterrows():
        for col in ['Forward index 5-3', 'Reverse index 5-3']:
            if row[col] == '' or set(row[col]) - set('ACGT'):
                raise ValueError(f'Invalid tag "{row[col]}" ({col}, sample {row["ID"]}): please use only A, C, G and T.')
        if row['Quality'] not in qualities:
            raise ValueError(f'Unknown quality "{row["Quality"]}" (sample {row["ID"]}). Choose from: {", ".join(qualities)}')
    duplicated = samples_df[samples_df.duplicated(['Forward index 5-3', 'Reverse index 5-3'], keep=False)]
    if not duplicated.empty:
        raise ValueError('These samples have the same tags: ' + ', '.join(duplicated['ID']) + '. Each sample needs its own tags.')
    if samples_df['ID'].duplicated().any():
        raise ValueError('Each sample needs its own ID: ' + ', '.join(samples_df[samples_df['ID'].duplicated()]['ID']))

    # Community
    community_df = community_df.fillna(0).copy()
    community_df.columns = [str(i) for i in community_df.columns]
    community_df['Hash'] = community_df['Hash'].astype(str).str.strip()
    for sample_id in samples_df['Sample'].unique():
        if sample_id not in community_df.columns:
            raise ValueError(f'The sample "{sample_id}" is missing in the sheet "Community"!')
    for hash_id in community_df['Hash']:
        if hash_id not in sequences:
            raise ValueError(f'The sequence "{hash_id}" (sheet "Community") is not in the FASTA file!')
    community_df = community_df.melt(id_vars='Hash', value_vars=list(samples_df['Sample'].unique()), var_name='Sample', value_name='Reads')
    community_df['Reads'] = community_df['Reads'].astype(int)
    community_df = community_df[community_df['Reads'] > 0]
    if community_df.empty:
        raise ValueError('The community is empty: please enter reads for at least one sequence.')
    return samples_df, community_df

########################################################################################################################
# Step 2: simulation
def make_amplicon(sample, barcode):
    # forward index + forward primer + barcode + reverse primer (reverse complement) + reverse index (reverse complement)
    return (str(sample['Forward index 5-3']).upper() + resolve_primer(str(sample['Forward primer 5-3']))
            + barcode
            + reverse_complement(resolve_primer(str(sample['Reverse primer 5-3'])))
            + reverse_complement(str(sample['Reverse index 5-3']).upper()))

def write_amplicons(community_df, quality_samples_df, sequences, tag_jumps, amplicon_fasta):
    # One reference sequence per sample (tags) and sequence, for the samples of one quality. Badread draws reads in proportion
    # to depth x length, so depth = reads / length. Tag jumps: a part of the reads of a sample gets the tags of the other samples.
    references = {}
    lengths = []
    samples = {row['Sample']: row for _, row in quality_samples_df.iterrows()}
    with open(amplicon_fasta, 'w') as f:
        for sample_id, hash_id, reads in community_df[['Sample', 'Hash', 'Reads']].values.tolist():
            other_samples = [i for i in samples if i != sample_id]
            jump_reads = reads * tag_jumps / 100 if other_samples else 0
            targets = [(sample_id, reads - jump_reads)] + [(other, jump_reads / len(other_samples)) for other in other_samples]
            for tag_sample, n_reads in targets:
                if n_reads <= 0:
                    continue
                amplicon = make_amplicon(samples[tag_sample], sequences[hash_id][1])
                reference = f'ref_{len(references) + 1}'
                references[reference] = (samples[tag_sample]['ID'], hash_id, samples[sample_id]['ID']) # (tags of, sequence, true sample)
                lengths.append(len(amplicon))
                f.write(f'>{reference} depth={n_reads / len(amplicon)}\n{amplicon}\n')
    return references, lengths

def run_badread(badread, amplicon_fasta, settings, n_bases, fragment_length, seed, threads, output_fastq):
    # Fixed fragment length (stdev 0) >= the longest amplicon: every read is a complete amplicon (from a random strand)
    command = [badread, 'simulate', '--reference', str(amplicon_fasta), '--quantity', str(n_bases),
               '--length', f'{fragment_length},0',
               '--identity', settings['identity'],
               '--error_model', settings['error_model'], '--qscore_model', settings['qscore_model'],
               '--glitches', settings['glitches'],
               '--junk_reads', str(settings['junk_reads']), '--random_reads', str(settings['random_reads']),
               '--chimeras', str(settings['chimeras']),
               '--seed', str(seed), '--threads', str(threads)]
    print(' '.join(command))
    with gzip.open(output_fastq, 'wt') as out:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        for line in process.stdout:
            out.write(line)
        process.wait()
    if process.returncode != 0:
        raise ValueError(f'Badread failed (exit code {process.returncode}).')

def read_truth(fastq_file, references, sequences):
    # The origin of each read is written in its header, e.g. "@uuid ref_3,+strand,0-310 length=312 ... read_identity=98.1%"
    rows = []
    with gzip.open(fastq_file, 'rt') as f:
        for i, line in enumerate(f):
            if i % 4 != 0:
                continue
            fields = line[1:].split()
            read_id = fields[0]
            components = [j for j in fields[1:] if '=' not in j]
            identity = float([j for j in fields if j.startswith('read_identity=')][0].replace('read_identity=', '').replace('%', ''))
            if 'chimera' in components:
                rows.append([read_id, 'chimera', '', '', '', '', '', identity])
            elif components[0] in ['junk_seq', 'random_seq']:
                rows.append([read_id, components[0], '', '', '', '', '', identity])
            else:
                reference, strand, _ = components[0].split(',')
                tag_sample, hash_id, true_sample = references[reference]
                read_type = 'amplicon' if tag_sample == true_sample else 'tag_jump'
                rows.append([read_id, read_type, tag_sample, hash_id, sequences[hash_id][0], true_sample, strand, identity])
    return pd.DataFrame(rows, columns=['Read', 'Type', 'Sample (tags)', 'Hash', 'Taxon', 'Sample (true)', 'Strand', 'Read identity (%)'])

def simulation_files(project_folder, samples_df):
    # The raw data files of a simulation (one per quality) in an APSCALE-Nanopore project
    project_folder = Path(project_folder)
    project_name = project_folder.name.replace('_apscale_nanopore', '')
    selected_qualities = [q for q in qualities if q in samples_df['Quality'].astype(str).values]
    return {q: project_folder / '1_raw_data' / 'data' / f'{project_name}_sim_{q}.fastq.gz' for q in selected_qualities}

def simulate_into_project(sequences, samples_df, community_wide_df, project_folder, tag_jumps=0, seed=1, threads=4, badread='badread'):
    # Simulates the reads of all qualities into one APSCALE-Nanopore project and returns the created raw data files
    if shutil.which(badread) is None:
        raise ValueError('Badread was not found. Install it, e.g.: conda install -c conda-forge -c bioconda badread')
    project_folder = Path(project_folder)
    project_name = project_folder.name.replace('_apscale_nanopore', '')
    settings_xlsx = project_folder / f'{project_name}_settings.xlsx'
    if not settings_xlsx.exists():
        raise ValueError(f'Could not find the settings file "{settings_xlsx}". Please select an APSCALE-Nanopore project.')
    samples_df, community_df = check_input(samples_df, community_wide_df, sequences)
    raw_files = simulation_files(project_folder, samples_df)
    for raw_file in raw_files.values():
        if raw_file.exists():
            raise ValueError(f'"{raw_file.name}" already exists in this project. Please use a new project for a new simulation.')
    print(f'{community_df["Hash"].nunique()} sequences, {community_df["Sample"].nunique()} samples x {len(raw_files)} qualities, '
          f'{community_df["Reads"].sum():,} reads per quality, {tag_jumps}% tag jumps.')

    # Ground truth folder: input sequences and community
    truth_folder = project_folder / 'ground_truth'
    os.makedirs(truth_folder, exist_ok=True)
    # The folders of an APSCALE-Nanopore project (if any is missing)
    from apscale_nanopore.__main__ import project_folders, data_folders
    for folder in project_folders:
        os.makedirs(project_folder / folder / 'data' if folder in data_folders else project_folder / folder, exist_ok=True)
    with open(truth_folder / 'sequences.fasta', 'w') as f:
        for hash_id, (taxon, seq) in sequences.items():
            f.write(f'>{hash_id};{taxon.replace(" ", "_")}\n{seq}\n')
    with pd.ExcelWriter(truth_folder / 'community.xlsx', engine='openpyxl') as writer:
        samples_df.to_excel(writer, sheet_name='Samples', index=False)
        community_wide_df.to_excel(writer, sheet_name='Community', index=False)

    # One raw data file per quality
    all_truth = []
    for quality, raw_file in raw_files.items():
        print(f'\n=== {quality} ===')
        random.seed(seed) # the same primer variants for every quality
        amplicon_fasta = truth_folder / f'amplicons_{quality}.fasta'
        references, lengths = write_amplicons(community_df, samples_df[samples_df['Quality'] == quality], sequences, tag_jumps, amplicon_fasta)
        n_bases = int(community_df['Reads'].sum() * np.mean(lengths))
        run_badread(badread, amplicon_fasta, qualities[quality], n_bases, max(lengths), seed, threads, raw_file)
        truth_df = read_truth(raw_file, references, sequences)
        truth_df.insert(1, 'Quality', quality)
        all_truth.append(truth_df)
        print(f'{len(truth_df):,} reads: ' + ', '.join(f'{n:,} {t}' for t, n in truth_df['Type'].value_counts().items())
              + f' | median read identity {truth_df["Read identity (%)"].median():.1f}%')

    # Ground truth: origin of each read, and reads per sequence and sample (columns = samples of the read table)
    truth_df = pd.concat(all_truth)
    truth_df.to_csv(truth_folder / f'{project_name}_reads.tsv.gz', sep='\t', index=False)
    sample_ids = samples_df['ID'].tolist()
    with pd.ExcelWriter(truth_folder / f'{project_name}_truth_table.xlsx', engine='openpyxl') as writer:
        # Sheet 1: correctly tagged reads per sequence and sample (what a perfect pipeline should find)
        # Sheet 2: tag jumps per sequence and sample (reads that carry the tags of this sample, but come from another sample)
        for read_type, sheet_name in [('amplicon', 'Amplicon reads'), ('tag_jump', 'Tag jumps')]:
            reads = truth_df[truth_df['Type'] == read_type]
            table = reads.groupby(['Hash', 'Taxon', 'Sample (tags)']).size().unstack(fill_value=0).reindex(columns=sample_ids, fill_value=0)
            table.to_excel(writer, sheet_name=sheet_name)

    # Settings file: the sheet "Demultiplexing" gets the simulated samples, the sheet "Settings" is kept
    settings_df = pd.read_excel(settings_xlsx, sheet_name='Settings')
    demultiplexing_columns = pd.read_excel(settings_xlsx, sheet_name='Demultiplexing').columns
    demultiplexing_df = samples_df.reindex(columns=demultiplexing_columns).fillna('')
    with pd.ExcelWriter(settings_xlsx, engine='openpyxl') as writer:
        demultiplexing_df.to_excel(writer, sheet_name='Demultiplexing', index=False)
        settings_df.to_excel(writer, sheet_name='Settings', index=False)
    return list(raw_files.values())

########################################################################################################################
# Command line
def main():
    parser = argparse.ArgumentParser(description='Simulate Nanopore amplicon datasets of different qualities with Badread.')
    subparsers = parser.add_subparsers(dest='command', required=True)

    template_parser = subparsers.add_parser('template', help='Step 1: create the input table (samples and community) from a FASTA file.')
    template_parser.add_argument('-fasta', required=True, help='FASTA file: barcode sequences (between the primers), headers "HASH;Taxon" as exported by TTT, or only the species name.')
    template_parser.add_argument('-o', '--output', required=True, help='Input table to create (.xlsx), e.g. samples.xlsx.')
    template_parser.add_argument('-n_samples', type=int, default=4, help='Number of samples (per quality). [Default: 4]')
    template_parser.add_argument('-fwd', default='', help="Forward primer (5'-3').")
    template_parser.add_argument('-rev', default='', help="Reverse primer (5'-3').")
    template_parser.add_argument('-reads', type=int, default=10000, help='Reads per sample (sequencing depth). [Default: 10000]')
    template_parser.add_argument('-unique', action='store_true', help='Unique samples: each sequence in exactly one sample (to test tag jumping).')
    template_parser.add_argument('-presence', type=float, default=0.5, help='Otherwise: chance that a sequence is in a sample. [Default: 0.5]')
    template_parser.add_argument('-qualities', default=','.join(qualities), help=f'Qualities, separated by commas. [Default: {",".join(qualities)}]')
    template_parser.add_argument('-seed', type=int, default=1, help='Seed for reproducible tags and communities. [Default: 1]')

    simulate_parser = subparsers.add_parser('simulate', help='Step 2: simulate the reads into an APSCALE-Nanopore project.')
    simulate_parser.add_argument('-fasta', required=True, help='The same FASTA file as in step 1.')
    simulate_parser.add_argument('-samples', required=True, help='Input table of step 1 (sheets "Samples" and "Community").')
    simulate_parser.add_argument('-p', '--project', required=True, help='APSCALE-Nanopore project folder (e.g. created with "apscale_nanopore create").')
    simulate_parser.add_argument('-tag_jumps', type=float, default=0, help='Reads that get the tags of another sample (%%). [Default: 0]')
    simulate_parser.add_argument('-seed', type=int, default=1, help='Seed for reproducible datasets. [Default: 1]')
    simulate_parser.add_argument('-threads', type=int, default=4, help='Threads for Badread. [Default: 4]')
    simulate_parser.add_argument('-badread', default='badread', help='Path to the Badread program. [Default: badread]')

    args = parser.parse_args()
    try:
        sequences = read_fasta(args.fasta)
        if args.command == 'template':
            # The input table is an Excel file (e.g. "-o ruwer.fasta" becomes "ruwer.xlsx")
            if not args.output.endswith('.xlsx'):
                args.output = str(Path(args.output).with_suffix('.xlsx'))
                print(f'Note: the input table is an Excel file, it is saved as "{args.output}".')
            selected_qualities = [i.strip() for i in args.qualities.split(',')]
            for quality in selected_qualities:
                if quality not in qualities:
                    raise ValueError(f'Unknown quality "{quality}". Choose from: {", ".join(qualities)}')
            samples_df, community_df = make_template(sequences, args.n_samples, args.fwd, args.rev, args.reads,
                                                     args.unique, args.presence, args.seed, selected_qualities)
            with pd.ExcelWriter(args.output, engine='openpyxl') as writer:
                samples_df.to_excel(writer, sheet_name='Samples', index=False)
                community_df.to_excel(writer, sheet_name='Community', index=False)
            print(f'Created "{args.output}" with {len(sequences)} sequences ({community_df["Taxon"].nunique()} taxa), '
                  f'{args.n_samples} samples and {len(selected_qualities)} qualities.')
            print('Edit the sheets "Samples" (tags) and "Community" (reads per sequence and sample, 0 = absent), then run the step "simulate".')
        else:
            samples_df = pd.read_excel(args.samples, sheet_name='Samples').fillna('')
            community_df = pd.read_excel(args.samples, sheet_name='Community')
            raw_files = simulate_into_project(sequences, samples_df, community_df, args.project, args.tag_jumps,
                                              args.seed, args.threads, args.badread)
            print(f'\nDone! Simulated {len(raw_files)} raw data files into "{args.project}". '
                  'Run APSCALE-Nanopore on this project; the ground truth is in its folder "ground_truth".')
    except ValueError as error:
        print(f'Error: {error}')
        sys.exit(1)

if __name__ == '__main__':
    main()
