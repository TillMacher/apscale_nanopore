import argparse
import glob
import math
import multiprocessing
import os
import statistics
import sys
from datetime import datetime
from pathlib import Path
import time
import shutil
import gzip
import pandas as pd
from tqdm import tqdm
import subprocess
from joblib import Parallel, delayed
from Bio import SeqIO
import hashlib
from collections import defaultdict
import platform
from Bio.SeqIO import SeqRecord
from Bio.Seq import reverse_complement, Seq
import numpy as np
import plotly.graph_objects as go
import plotly.express as px
import subprocess, sys, os
from openpyxl import load_workbook
import signal
import socket
import urllib.request
import webbrowser

# project_folder = Path('/Volumes/Coruscant/APSCALE_projects/naturalis_dataset_apscale_nanopore')
# project_settings_files = '/Users/tillmacher/Documents/GitHub/apscale_nanopore/apscale_nanopore/default_settings.xlsx'
# settings_df = pd.read_excel(project_settings_files, sheet_name='Settings')
# demultiplexing_df = pd.read_excel(project_settings_files, sheet_name='Demultiplexing').fillna('')
# cpu_count = "auto"

def check_cpu_count(cpu_count):
    max_cpu = multiprocessing.cpu_count()
    # Always use at least 1 core (e.g. on computers with only 2 cores)
    auto_cpu = max(1, max_cpu - 2)
    if str(cpu_count).strip() in ['auto', '']:
        return auto_cpu
    cpu_count = int(float(cpu_count)) # the value can also be a text, e.g. "8"
    if cpu_count >= max_cpu or cpu_count < 1:
        return auto_cpu
    else:
        return cpu_count

def mean_read_quality(phred_scores):
    # Mean quality of a read, calculated as in Dorado, chopper and NanoFilt: average of the error probabilities, converted back to a Q-score.
    # (The plain average of the Q-values overrates bad reads, because Q-values are logarithmic:
    #  e.g. reads with 95% identity (~Q13) have an average Q-value of ~28.)
    mean_error = np.mean(10 ** (-np.array(phred_scores) / 10))
    return -10 * np.log10(mean_error)

def count_fasta_sequences(fasta_file):
    # Count the sequences of a fasta file (more robust than reading the vsearch output)
    if not Path(fasta_file).exists():
        return 0
    with open(fasta_file) as f:
        return sum(1 for line in f if line.startswith('>'))

def check_dependencies(tools=["cutadapt", "vsearch", "swarm", "blastn"]):
    missing = []
    for tool in tools:
        if shutil.which(tool) is None:
            missing.append(tool)

    if missing:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Missing required tools:')
        for tool in missing:
            print(f" - {tool}")
        print(f'{datetime.now().strftime("%H:%M:%S")} - Please install the missing dependencies and ensure they are in your PATH.')
        sys.exit(1)
    else:
        print(f'{datetime.now().strftime("%H:%M:%S")} - All required tools are installed and accessible.')

def quality_report(project_folder, sub_folder):
    # Set parameters
    folder = project_folder / sub_folder / 'data'
    output_folder = project_folder / '8_nanopore_report' / 'data'

    # Get all .fastq or .fastq.gz files
    fastq_files = folder.glob('*.fastq')
    fastq_gz_files = folder.glob('*.fastq.gz')

    cpu_count = check_cpu_count('auto')

    def analyse_reads(fastq_file, output_folder, compressed):
        """Analyze read qualities and lengths and create summary plots."""

        # Extract name
        name = fastq_file.name.replace('.fastq.gz', '') if compressed else fastq_file.name.replace('.fastq', '')

        # Create output folder
        outdir = output_folder / name
        os.makedirs(outdir, exist_ok=True)

        # Choose appropriate open method
        open_func = gzip.open if compressed else open

        mean_qualities = []
        read_lengths = []

        with open_func(fastq_file, "rt") as handle:
            for record in SeqIO.parse(handle, "fastq"):
                phred_scores = record.letter_annotations["phred_quality"]
                if phred_scores:
                    mean_q = math.ceil(mean_read_quality(phred_scores))
                else:
                    mean_q = 0
                mean_qualities.append(mean_q)
                read_lengths.append(len(record.seq))

        # Empty files cannot be plotted
        if len(read_lengths) == 0:
            print(f'{datetime.now():%H:%M:%S} - "{name}" contains no reads, skipping.')
            return

        df = pd.DataFrame({
            "MeanQuality": mean_qualities,
            "ReadLength": read_lengths
        })

        # ----------------------------------------
        # Plot 1: Distribution of Mean Phred Scores
        # ----------------------------------------
        fig1 = go.Figure()
        fig1.add_trace(go.Histogram(
            x=df["MeanQuality"],
            xbins=dict(start=0, end=60, size=1),
            marker_color='steelblue',
            name='Mean Quality',
            opacity=0.9
        ))
        # Add background color zones
        fig1.add_vrect(x0=0, x1=20, fillcolor="red", opacity=0.1, layer="below", line_width=0)
        fig1.add_vrect(x0=20, x1=30, fillcolor="yellow", opacity=0.1, layer="below", line_width=0)
        fig1.add_vrect(x0=30, x1=60, fillcolor="green", opacity=0.05, layer="below", line_width=0)

        fig1.update_layout(
            title='Distribution of Mean Phred Scores',
            xaxis_title='Mean Phred Score',
            yaxis_title='Read Count',
            template='simple_white',
            height=500,
        )
        fig1.write_html(outdir / f'{name}_mean_phred_distribution.html')

        # ----------------------------------------
        # Plot 2: Distribution of Read Lengths
        # ----------------------------------------
        fig2 = go.Figure()
        fig2.add_trace(go.Histogram(
            x=df["ReadLength"],
            xbins=dict(start=0, end=max(read_lengths) + 1, size=5),
            marker_color='indianred',
            name='Read Length',
            opacity=0.85
        ))

        fig2.update_layout(
            title='Distribution of Read Lengths',
            xaxis_title='Read Length (bp)',
            yaxis_title='Read Count',
            template='simple_white',
            height=500
        )
        fig2.write_html(outdir / f'{name}_read_length_distribution.html')

        # ----------------------------------------
        # Plot 3: Mean Quality vs. Read Length
        # ----------------------------------------
        fig3 = go.Figure()
        fig3.add_trace(go.Scatter(
            x=df["ReadLength"],
            y=df["MeanQuality"],
            mode='markers',
            marker=dict(size=4, opacity=0.5, color=df["MeanQuality"], colorscale='algae', showscale=True),
            name='Length vs Quality'
        ))

        # Add background coloring for y-axis quality zones
        fig3.add_shape(type="rect", x0=0, x1=max(read_lengths), y0=0, y1=20, fillcolor="red", opacity=0.05,
                       layer="below", line_width=0)
        fig3.add_shape(type="rect", x0=0, x1=max(read_lengths), y0=20, y1=30, fillcolor="yellow", opacity=0.05,
                       layer="below", line_width=0)
        fig3.add_shape(type="rect", x0=0, x1=max(read_lengths), y0=30, y1=60, fillcolor="green", opacity=0.03,
                       layer="below", line_width=0)
        fig3.update_yaxes(rangemode='tozero')
        fig3.update_xaxes(rangemode='tozero')
        fig3.update_layout(
            title='Mean Quality vs. Read Length',
            xaxis_title='Read Length (bp)',
            yaxis_title='Mean Phred Quality',
            template='simple_white',
            height=500
        )
        fig3.write_html(outdir / f'{name}_quality_vs_length.html')

        # ----------------------------------------
        # Plot 4: Boxplot of Quality per Read Length Bin
        # ----------------------------------------
        df["LengthBin"] = pd.cut(df["ReadLength"], bins=range(0, max(read_lengths) + 50, 50))

        fig4 = go.Figure()
        for name_, group in df.groupby("LengthBin", observed=False):
            fig4.add_trace(go.Box(
                y=group["MeanQuality"],
                name=str(name_),
                boxpoints=False,
                marker_color='darkslateblue',
                line=dict(width=1)
            ))

        fig4.update_layout(
            title="Mean Quality by Read Length Bins (50 bp)",
            xaxis_title="Read Length Bin (bp)",
            yaxis_title="Mean Phred Score",
            template='simple_white',
            height=500
        )
        fig4.write_html(outdir / f'{name}_boxplot_quality_by_lengthbin.html')

        print(f'{datetime.now():%H:%M:%S} - Finished analysing "{name}".')

    # Run in parallel
    Parallel(n_jobs=cpu_count, backend='loky')(delayed(analyse_reads)(fastq_file, output_folder, False) for fastq_file in fastq_files)
    Parallel(n_jobs=cpu_count, backend='loky')(delayed(analyse_reads)(fastq_file, output_folder, True) for fastq_file in fastq_gz_files)

def is_file_still_writing(filepath, wait_time=1.0):
    initial_size = os.path.getsize(filepath)
    time.sleep(wait_time)
    current_size = os.path.getsize(filepath)
    return initial_size != current_size

def open_file(filepath):
    system = platform.system()
    if system == 'Windows':
        os.startfile(filepath)
    elif system == 'Darwin':  # macOS
        subprocess.run(['open', filepath])
    else:  # Linux and others
        subprocess.run(['xdg-open', filepath])

# Folders of an APSCALE-Nanopore project. Only these folders get a "data" folder:
# 7_taxonomic_assignment contains one folder per taxonomic assignment, 9_results the taxon table for TaxonTableTools2
project_folders = ['1_raw_data', '2_index_demultiplexing', '3_primer_trimming', '4_quality_filtering', '5_clustering_denoising',
                   '6_read_table', '7_taxonomic_assignment', '8_nanopore_report', '9_results']
data_folders = ['1_raw_data', '2_index_demultiplexing', '3_primer_trimming', '4_quality_filtering', '5_clustering_denoising',
                '6_read_table', '8_nanopore_report']

def create_project(project_folder, project_name):

    # Create subfolders (with a "data" folder where it is used)
    for folder in project_folders:
        if folder in data_folders:
            os.makedirs(project_folder.joinpath(folder, 'data'), exist_ok=True)
        else:
            os.makedirs(project_folder.joinpath(folder), exist_ok=True)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Created "{folder}" folder.')

    res = input('Is your data already demultiplexed (y/n): ')
    if res.upper() == 'Y':
        default_settings_file = Path(__file__).resolve().parent.joinpath('default_settings_nd.xlsx')
        project_settings_file = project_folder.joinpath(project_name + '_settings.xlsx')
        shutil.copyfile(default_settings_file, project_settings_file)

        print('')
        print(f'{datetime.now().strftime("%H:%M:%S")} - Please copy your samples to the 1_raw_data/data folder.')
        print(f'{datetime.now().strftime("%H:%M:%S")} - Then run the "import_raw_data" command:')
        print(f'          $ apscale_nanopore import_raw_data -p {project_name}_apscale_nanopore')
        print(f'{datetime.now().strftime("%H:%M:%S")} - Next, fill out the "Demultiplexing" sheet.')
        print('')

    else:
        default_settings_file = Path(__file__).resolve().parent.joinpath('default_settings.xlsx')
        project_settings_file = project_folder.joinpath(project_name + '_settings.xlsx')
        shutil.copyfile(default_settings_file, project_settings_file)

    print(f'{datetime.now().strftime("%H:%M:%S")} - Created settings file.')
    print(f'{datetime.now().strftime("%H:%M:%S")} - Copy your data into the "1_raw_data/data" folder.')
    print(f'{datetime.now().strftime("%H:%M:%S")} - Adjust the settings file.')
    res = input('Open in settings file Excel? (y/n): ')
    if res.upper() == 'Y':
        open_file(project_settings_file)
    print(f'{datetime.now().strftime("%H:%M:%S")} - Then run:')
    print(f'          $ apscale_nanopore run -p {project_name}_apscale_nanopore')
    print('')

def import_raw_data(project_folder, settings_file, demultiplexing_df):
    wb = load_workbook(settings_file)
    ws1 = wb["Demultiplexing"]

    raw_data_folder = project_folder.joinpath('1_raw_data', 'data')
    raw_data_files = sorted(glob.glob(str(raw_data_folder / '*.fastq*')))

    # Keep the primers and lengths of the first row for all samples (only the IDs have to be added)
    demultiplexing_df = demultiplexing_df.fillna('')
    first_row = {}
    if len(demultiplexing_df) != 0:
        first_row = demultiplexing_df.iloc[0].to_dict()

    rows = []
    for f in raw_data_files:
        row = {col: '' for col in demultiplexing_df.columns}
        for col in ['Forward primer 5-3', 'Reverse primer 5-3', 'Minimum length', 'Maximum length']:
            row[col] = first_row.get(col, '')
        row['ID'] = Path(f).name.replace('.gz', '').replace('.fastq', '')
        rows.append(row)
    new_demultiplexing_df = pd.DataFrame(rows, columns=demultiplexing_df.columns)

    ws1.delete_rows(1, ws1.max_row)
    ws1.append(list(new_demultiplexing_df.columns))
    for row in new_demultiplexing_df.itertuples(index=False, name=None):
        ws1.append(row)
    wb.save(settings_file)

def apscale_nanopore_watch_folder(project_folder, settings_df, demultiplexing_df, steps, skip_demultiplexing):

    try:
        while True:
            # Define folders
            raw_data_folder = project_folder.joinpath('1_raw_data', 'data')
            raw_tmp_folder = project_folder.joinpath('1_raw_data', 'tmp')
            os.makedirs(raw_tmp_folder, exist_ok=True)

            # Scan for files
            print(f'{datetime.now().strftime("%H:%M:%S")} - Scanning for files...')
            main_files = [i for i in glob.glob(str(raw_data_folder.joinpath('*.fastq*')))]
            main_files = {Path(file).name:Path(file) for file in main_files}

            # Collect number of available CPUs
            cpu_count = settings_df[settings_df['Category'] == 'cpu count']['Variable'].values.tolist()[0]
            cpu_count = check_cpu_count(cpu_count)

            # Gzip files if required
            for name, file in main_files.items():
                suffix = file.suffix
                if suffix == ".fastq":
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Zipping {name}...')
                    file_gz = Path(str(file) + '.gz')
                    with open(file, 'rb') as f_in:
                        with gzip.open(file_gz, 'wb') as f_out:
                            shutil.copyfileobj(f_in, f_out)
                    time.sleep(0.1)
                    os.remove(file)
                    main_files[name] = file_gz

            # Sleep if no files are present
            if len(main_files) == 0:
                print(f'{datetime.now().strftime("%H:%M:%S")} - Could not find any files to process! Waiting for new files...')
                time.sleep(2)

            # Analyse files if present
            else:

                print(f'{datetime.now().strftime("%H:%M:%S")} - Found {len(main_files)} file(s) to process!\n')

                # Analyse the files
                i = 0
                for name, main_file in main_files.items():
                    # Check if file is still being written
                    while is_file_still_writing(main_file):
                        print("Waiting for file to finish writing...")
                        time.sleep(1)

                    # Start processing of the file
                    name = name.replace('.fastq.gz', '')
                    main_file = Path(main_file)

                    if skip_demultiplexing == False and "Index demultiplexing" in steps:
                        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting demultiplexing for: {name} ({i+1}/{len(main_files)})')
                        #=======# Index demultiplexing #=======#
                        cutadapt_index_demultiplexing(project_folder, main_file, settings_df, demultiplexing_df)
                        print(f'{datetime.now().strftime("%H:%M:%S")} - Finsihed demultiplexing for: {name} ({i+1}/{len(main_files)})')
                    elif skip_demultiplexing == True and "Index demultiplexing" in steps:
                        print(f'{datetime.now().strftime("%H:%M:%S")} - Skipping demultiplexing.')
                        print(f'{datetime.now().strftime("%H:%M:%S")} - Samples will be copied to the "2_index_demultiplexing" folder.')
                        # Still copy files to respective folder
                        files = glob.glob(str(project_folder.joinpath('1_raw_data', 'data', '*.fastq*')))
                        for file in files:
                            new_file = file.replace('1_raw_data', '2_index_demultiplexing')
                            shutil.copyfile(file, new_file)

                    # Move file to tmp folder
                    new_file = Path(str(raw_tmp_folder.joinpath(name)) + '.fastq.gz')
                    shutil.move(main_file, new_file)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Moved {name}...')
                    print('')
                    i += 1

                print(f'{datetime.now().strftime("%H:%M:%S")} - Starting raw-data processing for {len(main_files)} files.')
                print('')

                #=======# Primer trimming #=======#
                if "Primer trimming" in steps:
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Starting cutadapt primer trimming...')
                    fastq_files = glob.glob(str(project_folder.joinpath('2_index_demultiplexing', 'data', '*.fastq*')))
                    Parallel(n_jobs=cpu_count, backend='loky')(delayed(cutadapt_primer_trimming)(project_folder, fastq_file, settings_df, demultiplexing_df, skip_demultiplexing) for fastq_file in fastq_files)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished cutadapt primer trimming!')
                    print('')

                #=======# Quality filtering #=======#
                if "Quality filtering" in steps:
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Starting quality filtering...')
                    fastq_files = glob.glob(str(project_folder.joinpath('3_primer_trimming', 'data', '*.fastq.gz')))
                    Parallel(n_jobs=cpu_count, backend='loky')(delayed(python_quality_filtering)(project_folder, fastq_file, settings_df, demultiplexing_df, skip_demultiplexing) for fastq_file in fastq_files)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished quality filtering!')
                    print('')

                #=======# Denoising #=======#
                if "Clustering/denoising" in steps:
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Starting clustering/denoising...')
                    fasta_files = glob.glob(str(project_folder.joinpath('4_quality_filtering', 'data', '*.fasta')))
                    Parallel(n_jobs=cpu_count, backend='loky')(delayed(clustering_denoising)(project_folder, fasta_file, settings_df) for fasta_file in fasta_files)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished clustering/denoising...')
                    print('')

                #=======# Read table #=======#
                if "Read table" in steps:
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Starting to build read table...')
                    create_read_table(project_folder, settings_df)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished building read table!')
                    print('')

                #=======# Taxonomic assignment #=======#
                if "Tax. assignment" in steps:
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Starting taxonomic assignment...')
                    apscale_taxonomic_assignment(project_folder, settings_df)
                    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished taxonomic assignment!')
                    print('')

                # =======# Create report #=======#
                print(f'{datetime.now().strftime("%H:%M:%S")} - Collecting results...')
                create_report(project_folder)
                create_taxon_table(project_folder)
                print(f'{datetime.now().strftime("%H:%M:%S")} - Finished creating summary report!')
                print('')

                print(f'{datetime.now().strftime("%H:%M:%S")} - Finished raw-data processing for {len(main_files)} files.')
                print('')

    except KeyboardInterrupt:
        print('Stopping apscale nanopore live processing.')

def apscale_nanopore(project_folder, settings_df, demultiplexing_df, steps, skip_demultiplexing):

    # Define folders
    raw_data_folder = project_folder.joinpath('1_raw_data', 'data')
    raw_tmp_folder = project_folder.joinpath('1_raw_data', 'tmp')
    os.makedirs(raw_tmp_folder, exist_ok=True)

    # Scan for files
    print(f'{datetime.now().strftime("%H:%M:%S")} - Scanning for files...')
    main_files = [i for i in glob.glob(str(raw_data_folder.joinpath('*.fastq*')))]
    main_files = {Path(file).name:Path(file) for file in main_files}
    print(f'{datetime.now().strftime("%H:%M:%S")} - Found {len(main_files)} fastq raw data files.')
    print('')

    # Collect number of available CPUs
    cpu_count = settings_df[settings_df['Category'] == 'cpu count']['Variable'].values.tolist()[0]
    cpu_count = check_cpu_count(cpu_count)

    # Gzip files if required
    for name, file in main_files.items():
        suffix = file.suffix
        if suffix == ".fastq":
            print(f'{datetime.now().strftime("%H:%M:%S")} - Zipping {name}...')
            file_gz = Path(str(file) + '.gz')
            with open(file, 'rb') as f_in:
                with gzip.open(file_gz, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            time.sleep(0.1)
            os.remove(file)
            main_files[name] = file_gz

    # Demultiplex the files
    if skip_demultiplexing == False and "Index demultiplexing" in steps:
        # Remove the results of previous runs: demultiplexed reads are appended to the sample files,
        # so a re-run would otherwise duplicate all reads
        for folder in ['data', 'tmp']:
            for old_file in glob.glob(str(project_folder.joinpath('2_index_demultiplexing', folder, '*.fastq*'))):
                os.remove(old_file)
        i = 0
        for name, main_file in main_files.items():
            # Start processing of the file
            name = name.replace('.fastq.gz', '')
            main_file = Path(main_file)
            print(f'{datetime.now().strftime("%H:%M:%S")} - Starting demultiplexing for: {name} ({i+1}/{len(main_files)})')
            #=======# Index demultiplexing #=======#
            print(f'{datetime.now().strftime("%H:%M:%S")} - Starting cutadapt index demultiplexing...')
            cutadapt_index_demultiplexing(project_folder, main_file, settings_df, demultiplexing_df)
            print(f'{datetime.now().strftime("%H:%M:%S")} - Finished cutadapt index demultiplexing!')
            print('')
            i += 1

    elif skip_demultiplexing == True and "Index demultiplexing" in steps:
            print(f'{datetime.now().strftime("%H:%M:%S")} - Skipping demultiplexing.')
            print(f'{datetime.now().strftime("%H:%M:%S")} - Samples will be copied to the "2_index_demultiplexing" folder.')
            print('')
            # Still copy files to respective folder
            files = glob.glob(str(project_folder.joinpath('1_raw_data', 'data', '*.fastq*')))
            for file in files:
                new_file = file.replace('1_raw_data', '2_index_demultiplexing')
                shutil.copyfile(file, new_file)

    #=======# Primer trimming #=======#
    if "Primer trimming" in steps:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting cutadapt primer trimming...')
        fastq_files = glob.glob(str(project_folder.joinpath('2_index_demultiplexing', 'data', '*.fastq*')))
        Parallel(n_jobs=cpu_count, backend='loky')(delayed(cutadapt_primer_trimming)(project_folder, fastq_file, settings_df, demultiplexing_df, skip_demultiplexing) for fastq_file in fastq_files)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Finished cutadapt primer trimming!')
        print('')

    #=======# Quality filtering #=======#
    if "Quality filtering" in steps:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting quality filtering...')
        fastq_files = glob.glob(str(project_folder.joinpath('3_primer_trimming', 'data', '*.fastq.gz')))
        Parallel(n_jobs=cpu_count, backend='loky')(delayed(python_quality_filtering)(project_folder, fastq_file, settings_df, demultiplexing_df, skip_demultiplexing) for fastq_file in fastq_files)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Finished vsearch quality filtering!')
        print('')

    #=======# Denoising #=======#
    if "Clustering/denoising" in steps:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting clustering/denoising...')
        fasta_files = glob.glob(str(project_folder.joinpath('4_quality_filtering', 'data', '*.fasta')))
        Parallel(n_jobs=cpu_count, backend='loky')(delayed(clustering_denoising)(project_folder, fasta_file, settings_df) for fasta_file in fasta_files)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Finished clustering/denoising...')
        print('')

    #=======# Read table #=======#
    if "Read table" in steps:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting to build read table...')
        create_read_table(project_folder, settings_df)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Finished building read table!')
        print('')

    #=======# Taxonomic assignment #=======#
    if "Tax. assignment" in steps:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Starting taxonomic assignment...')
        apscale_taxonomic_assignment(project_folder, settings_df)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Finished taxonomic assignment!')
        print('')

    # =======# Create report #=======#
    print(f'{datetime.now().strftime("%H:%M:%S")} - Collecting results...')
    create_report(project_folder)
    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished creating summary report!')

    # =======# Taxon table for TaxonTableTools2 #=======#
    create_taxon_table(project_folder)
    print('')

def cutadapt_index_demultiplexing(project_folder, main_file, settings_df, demultiplexing_df):

    # Preprare output files
    # main_file = Path("/Users/tillmacher/Desktop/APSCALE_projects/test_dataset_apscale_nanopore/1_raw_data/data/merged_nanopore_data.fastq.gz")
    input_file = main_file
    name = input_file.name.replace('.fastq.gz', '')
    output_folder_tmp = project_folder.joinpath('2_index_demultiplexing', 'tmp')
    output_folder_data = project_folder.joinpath('2_index_demultiplexing', 'data')
    output_file = output_folder_tmp.joinpath("{name}_fwd.fastq")

    # Create tmp folder
    tmp_folder = project_folder.joinpath('2_index_demultiplexing', 'tmp')
    os.makedirs(tmp_folder, exist_ok=True)

    # Create reverse complement of untrimmed
    output_file_rc = output_folder_tmp.joinpath("{name}_rc.fastq")
    untrimmed_folder = project_folder.joinpath('2_index_demultiplexing', 'untrimmed')
    os.makedirs(untrimmed_folder, exist_ok=True)
    untrimmed_fastq = untrimmed_folder.joinpath('untrimmed.fastq')
    untrimmed_rc_fastq = untrimmed_folder.joinpath('untrimmed_rc.fastq')

    # Collect required settings
    number_of_errors = settings_df[settings_df['Category'] == 'allowed errors index']['Variable'].values.tolist()[0]
    cpu_count = settings_df[settings_df['Category'] == 'cpu count']['Variable'].values.tolist()[0]
    cpu_count = check_cpu_count(cpu_count)

    ##======## Demultuplexing forward reads ##======##
    # Run cutadapt demultiplexing
    g_args = []
    for _, row in demultiplexing_df.iterrows():
        # Create forward sequence
        fwd_seq = row['Forward index 5-3']
        # Create reverse sequence
        rvs_seq = reverse_complement(row['Reverse index 5-3'])
        # Combine to search sequence
        search_seq = f'{fwd_seq}...{rvs_seq}'
        g_args.extend(['-g', search_seq])

    # Run cutadapt demultiplexing
    try:
        command = f"cutadapt -e {number_of_errors} {' '.join(g_args)} --cores {cpu_count} -o {output_file} --untrimmed-output {untrimmed_fastq} --report=minimal {input_file}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        in_reads1 = int(stdout.split()[11])
        out_reads1 = int(stdout.split()[-3])
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished demultiplexing in 5\'-3\' orientation!')

    ##======## Demultuplexing RC reads ##======##
    # Vsearch reverse complement
    try:
        command = f"vsearch --fastx_revcomp {untrimmed_fastq} --fastqout {untrimmed_rc_fastq}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    if untrimmed_fastq.exists():
        os.remove(untrimmed_fastq)

    # Run cutadapt again
    try:
        command = f"cutadapt -e {number_of_errors} {' '.join(g_args)} --cores {cpu_count} -o {output_file_rc} --discard-untrimmed --report=minimal {untrimmed_rc_fastq}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        out_reads2 = int(stdout.split()[-3])
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished demultiplexing in 3\'-5\' orientation!')

    try:
        reads_perc = round((out_reads1 + out_reads2) / in_reads1 * 100, 2)
    except ZeroDivisionError:
        reads_perc = 0
    print(f'{datetime.now().strftime("%H:%M:%S")} - Finished demultiplexing of {name}: {in_reads1:,} -> {out_reads1 + out_reads2:,} reads ({reads_perc}% passed).')

    if untrimmed_folder.exists():
        shutil.rmtree(untrimmed_folder)

    ##======## Merge files ##======##
    # Collect all .fastq files (uncompressed)
    demultiplexed_fwd_files = sorted(glob.glob(str(output_folder_tmp.joinpath('*_fwd.fastq'))))
    demultiplexed_rc_files = sorted(glob.glob(str(output_folder_tmp.joinpath('*_rc.fastq'))))

    # Only continue if files were demultiplexed
    if len(demultiplexed_fwd_files) == 0:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Error: Could not find any demultiplexed files!')
        return

    # Define merging function (uncompressed)
    def cat_files(output_folder_data, tmp_file_fwd, tmp_file_rc, bufsize=1024 * 1024):
        index = int(Path(tmp_file_fwd).name.replace('_fwd.fastq', '')) - 1
        sample_id = demultiplexing_df['ID'][index]
        output_file = output_folder_data.joinpath(f'{sample_id}.fastq')
        with open(output_file, "ab") as out:
            for fname in [tmp_file_fwd, tmp_file_rc]:
                # The rc file can be missing if no reads were found in 3'-5' orientation
                if Path(fname).exists():
                    with open(fname, "rb") as f:
                        while chunk := f.read(bufsize):
                            out.write(chunk)
                    os.remove(fname)
        print(f'{datetime.now().strftime("%H:%M:%S")} - Merged and saved {sample_id}!')

    # Combine the fwd and rc file of the same sample (matched by name, not by list position)
    for tmp_file_fwd in demultiplexed_fwd_files:
        tmp_file_rc = tmp_file_fwd.replace('_fwd.fastq', '_rc.fastq')
        cat_files(output_folder_data, tmp_file_fwd, tmp_file_rc)

def cutadapt_primer_trimming(project_folder, file, settings_df, demultiplexing_df, skip_demultiplexing):

    # Preprare output files
    # file = '/Volumes/Coruscant/APSCALE_projects/test_dataset_apscale_nanopore/2_index_demultiplexing/data/3_subset.fastq.gz'
    input_file = Path(file)
    name = input_file.name.replace('.fastq', '').replace('.gz', '')
    output_folder_data = project_folder.joinpath('3_primer_trimming', 'data')
    output_file = output_folder_data.joinpath(f"{name}_trimmed.fastq.gz")

    # Also save the untrimmed reads
    # Create reverse complement of untrimmed
    untrimmed_folder = project_folder.joinpath('3_primer_trimming', 'untrimmed')
    os.makedirs(untrimmed_folder, exist_ok=True)
    output_file_untrimmed = untrimmed_folder.joinpath(f"{name}_untrimmed.fastq")
    output_file_untrimmed_rc = untrimmed_folder.joinpath(f"{name}_untrimmed_rc.fastq")
    output_file_rc = output_folder_data.joinpath(f"{name}_trimmed_rc.fastq.gz")
    tmp_file = untrimmed_folder.joinpath(f"{name}_tmp.fastq.gz")

    # Collect required settings
    number_of_errors = settings_df[settings_df['Category'] == 'allowed errors primer']['Variable'].values.tolist()[0]

    # Run cutadapt demultiplexing
    # Create forward sequence
    # Check if index demultiplexing is required
    try:
        # Compare as text: IDs like "1" are read as numbers from Excel
        sub_df = demultiplexing_df[demultiplexing_df['ID'].astype(str) == name]
        fwd_seq = sub_df['Forward primer 5-3'].values.tolist()[0]
        # Create reverse sequence
        rvs_seq_rc = reverse_complement(sub_df['Reverse primer 5-3'].values.tolist()[0])
        adapter = f'{fwd_seq}...{rvs_seq_rc}'
    except:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Could not find "{name}" in the Demultiplexing sheet!')
        return

    ##======## Trimming of reads in 5'-3' orientation ##======##
    # Run cutadapt demultiplexing and primer trimming
    try:
        command = f"cutadapt -e {number_of_errors} -g {adapter} --cores 1 -o {output_file} --untrimmed-output {output_file_untrimmed} --report=minimal {input_file}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        # You can now use `stdout` and `stderr` as variables
        in_reads1 = int(stdout.split()[11])
        out_reads1 = int(stdout.split()[-3])
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    ##======## Trimming of reads in 3'-5' orientation ##======##
    # Vsearch reverse complement
    try:
        command = f"vsearch --fastx_revcomp {output_file_untrimmed} --fastqout {output_file_untrimmed_rc}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    if output_file_untrimmed.exists():
        os.remove(output_file_untrimmed)

    # Run cutadapt primer trimming
    try:
        command = f"cutadapt -e {number_of_errors} -g {adapter} --cores 1 -o {output_file_rc} --discard-untrimmed --report=minimal {output_file_untrimmed_rc}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        # You can now use `stdout` and `stderr` as variables
        in_reads2 = int(stdout.split()[11])
        out_reads2 = int(stdout.split()[-3])
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    # Combine and overwrite
    with gzip.open(tmp_file, 'wb') as out_f:
        with gzip.open(output_file, 'rb') as f1:
            shutil.copyfileobj(f1, out_f)
        with gzip.open(output_file_rc, 'rb') as f2:
            shutil.copyfileobj(f2, out_f)

    # Replace original file with combined content
    os.replace(tmp_file, output_file)
    # Remove tmp files
    if output_file_untrimmed_rc.exists():
        os.remove(output_file_untrimmed_rc)
    if output_file_rc.exists():
        os.remove(output_file_rc)

    try:
        reads_perc = round((out_reads1 + out_reads2) / in_reads1 * 100, 2)
    except ZeroDivisionError:
        reads_perc = 0
    print(f'{datetime.now().strftime("%H:%M:%S")} - {name}: {in_reads1:,} -> {out_reads1 + out_reads2:,} reads ({reads_perc}% passed).')

def python_quality_filtering(project_folder, file, settings_df, demultiplexing_df, skip_demultiplexing):

    # Preprare output files
    # file = '/Users/tillmacher/Desktop/APSCALE_projects/test_dataset_apscale_nanopore/3_primer_trimming/data/Sample_3_trimmed.fastq.gz'
    input_file = Path(file)
    name = input_file.name.replace('.fastq.gz', '')
    output_folder_data = project_folder.joinpath('4_quality_filtering', 'data')
    # output files
    filtered_fasta = output_folder_data.joinpath(f'{name}_filtered.fasta')
    dereplicated_fasta = output_folder_data.joinpath(f'{name}_filtered_derep.fasta')

    # Collect required settings
    try:
        sub_df = demultiplexing_df[demultiplexing_df['ID'].astype(str) == name.replace('_trimmed', '')]
        min_len = sub_df['Minimum length'].values.tolist()[0]
        max_len = sub_df['Maximum length'].values.tolist()[0]
        trunc_val = settings_df[settings_df['Category'] == 'minimum quality']['Variable'].values.tolist()[0]
    except:
        print(f'{datetime.now().strftime("%H:%M:%S")} - Could not find "{name}" in the Demultiplexing sheet!')
        return

    # Run python-based quality filtering
    reads_1 = 0
    total_reads = 0

    with gzip.open(input_file, "rt") as in_handle, open(filtered_fasta, "w") as out_handle:
        for record in SeqIO.parse(in_handle, "fastq"):
            total_reads += 1
            phred_scores = record.letter_annotations["phred_quality"]
            read_length = len(record.seq)
            if not phred_scores:
                continue
            if mean_read_quality(phred_scores) >= float(trunc_val) and int(min_len) <= read_length <= int(max_len):
                fasta_record = SeqRecord(
                    Seq(str(record.seq)),
                    id=record.id,
                    description=""
                )
                SeqIO.write(fasta_record, out_handle, "fasta")
                reads_1 += 1

    # Run vsearch dereplication
    try:
        command = f"vsearch --threads 1 --derep_fulllength {filtered_fasta} --sizeout --relabel_sha1 --output {dereplicated_fasta}"
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        reads_2 = count_fasta_sequences(dereplicated_fasta)
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    try:
        reads_perc = round(reads_1 / total_reads * 100, 2)
    except ZeroDivisionError:
        reads_perc = 0
    print(f'{datetime.now().strftime("%H:%M:%S")} - {name.replace("_trimmed", "")}: {total_reads:,} -> {reads_1:,} reads ({reads_perc}% passed) -> {int(reads_2):,} (dereplication)')

    if filtered_fasta.exists():
        os.remove(filtered_fasta)

def clustering_denoising(project_folder, file, settings_df):

    # Preprare output files
    # file = '/Volumes/Coruscant/APSCALE_projects/naturalis_dataset_apscale_nanopore/4_quality_filtering/data/naturalis_sample_35_trimmed_filtered_derep.fasta'
    input_file = Path(file)
    name = input_file.name.replace('_trimmed_filtered_derep.fasta', '')
    output_folder_data = project_folder.joinpath('5_clustering_denoising', 'data')
    cluster_file = output_folder_data.joinpath(f'{name}_reads.fasta')

    # Collect required settings
    mode = settings_df[settings_df['Category'] == 'mode']['Variable'].values.tolist()[0]

    if mode == 'ESVs':
        representative = ''
    else:
        representative = settings_df[settings_df['Category'] == 'representative']['Variable'].values.tolist()[0]

    if mode == 'Swarms':
        d_value = settings_df[settings_df['Category'] == 'd']['Variable'].values.tolist()[0]
        # Run swarm denoising
        try:
            # Swarm has no consensus option: the seed (= centroid) is always used as representative
            command = f"swarm -d {d_value} --threads 1 -z --seeds {cluster_file} {input_file}"
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

    elif mode == 'ESVs':
        try:
            alpha_value = settings_df[settings_df['Category'] == 'alpha']['Variable'].values.tolist()[0]
            # Run vsearch denoising
            command = f"vsearch --cluster_unoise {input_file} --unoise_alpha {alpha_value} --threads 1 --sizein --sizeout --centroids {cluster_file} "
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

    elif mode == 'Swarm OTUs':
        try:
            d_value = settings_df[settings_df['Category'] == 'd']['Variable'].values.tolist()[0]
            representative = settings_df[settings_df['Category'] == 'representative']['Variable'].values.tolist()[0]
            # Run swarm denoising
            cluster_file_0 = output_folder_data.joinpath(f'{name}_swarms.fasta')
            # Swarm has no consensus option: use the seeds here (the consensus is calculated in the clustering step)
            command = f"swarm -d {d_value} --threads 1 -z --seeds {cluster_file_0} {input_file}"
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

        # Then clustering
        percid_value = settings_df[settings_df['Category'] == 'percid']['Variable'].values.tolist()[0]
        # Run vsearch clustering
        try:
            # choose output
            if representative == 'centroid':
                command = f"vsearch --cluster_size {cluster_file_0} --id {percid_value} --threads 1 --sizein --sizeout --centroids {cluster_file} "
            elif representative == 'consensus':
                command = f"vsearch --cluster_size {cluster_file_0} --id {percid_value} --threads 1 --sizein --sizeout --consout {cluster_file} "
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

        if cluster_file_0.exists():
            os.remove(cluster_file_0)
    else:
        # Initial denoising
        alpha_value = settings_df[settings_df['Category'] == 'alpha']['Variable'].values.tolist()[0]
        # Run vsearch denoising
        cluster_file_0 = output_folder_data.joinpath(f'{name}_denoise.fasta')
        try:
            command = f"vsearch --cluster_unoise {input_file} --unoise_alpha {alpha_value} --threads 1 --sizein --sizeout --centroids {cluster_file_0} "
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

        # Then clustering
        percid_value = settings_df[settings_df['Category'] == 'percid']['Variable'].values.tolist()[0]
        representative = settings_df[settings_df['Category'] == 'representative']['Variable'].values.tolist()[0]

        # Run vsearch clustering
        try:
            # choose output
            if representative == 'centroid':
                command = f"vsearch --cluster_size {cluster_file_0} --id {percid_value} --threads 1 --sizein --sizeout --centroids {cluster_file} "
            elif representative == 'consensus':
                command = f"vsearch --cluster_size {cluster_file_0} --id {percid_value} --threads 1 --sizein --sizeout --consout {cluster_file} "
            process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            stdout, stderr = process.communicate()
        except Exception as e:
            print("=== Cutadapt STDOUT ===")
            print(stdout if 'stdout' in locals() else "No STDOUT captured.")
            print("=== Cutadapt STDERR ===")
            print(stderr if 'stderr' in locals() else "No STDERR captured.")
            print("=== PYTHON ERROR ===")
            print(f"Error: {e}")
            sys.exit()

        if cluster_file_0.exists():
            os.remove(cluster_file_0)

    # Perform chimera detection
    nochimera_fasta = output_folder_data.joinpath(f'{name}_clusters_nochimera.fasta')
    try:
        command = f'vsearch --uchime3_denovo {cluster_file} --threads 1 --nonchimeras {nochimera_fasta}'
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        stdout, stderr = process.communicate()
        # Count the sequences directly (the vsearch output looks different if there are 0 sequences)
        n_clusters = count_fasta_sequences(cluster_file)
        nochimera_total = str(count_fasta_sequences(nochimera_fasta))
        if n_clusters == 0:
            nochimera_perc = '(0%)'
        else:
            nochimera_perc = f'({round(int(nochimera_total) / n_clusters * 100, 1)}%)'
    except Exception as e:
        print("=== Cutadapt STDOUT ===")
        print(stdout if 'stdout' in locals() else "No STDOUT captured.")
        print("=== Cutadapt STDERR ===")
        print(stderr if 'stderr' in locals() else "No STDERR captured.")
        print("=== PYTHON ERROR ===")
        print(f"Error: {e}")
        sys.exit()

    if nochimera_total == '0':
        print(f'{datetime.now().strftime("%H:%M:%S")} - {name}: Wrote 0 non-chimera {representative} {mode}.')
    else:
        print(f'{datetime.now().strftime("%H:%M:%S")} - {name}: Wrote {int(nochimera_total):,} {nochimera_perc} non-chimera {representative} {mode}.')
    if cluster_file.exists():
        os.remove(cluster_file)
    time.sleep(1)

def create_read_table(project_folder, settings_df):
    # Prepare output files
    swarm_files_path = project_folder.joinpath('5_clustering_denoising', 'data', '*_clusters_nochimera.fasta')
    swarm_files = [Path(i) for i in glob.glob(str(swarm_files_path))]
    data = defaultdict(lambda: defaultdict(int))  # nested dict: hash -> sample -> size
    seq_dict = {}  # hash -> sequence

    # Collect required settings
    min_reads = float(settings_df[settings_df['Category'] == 'minimum reads']['Variable'].values.tolist()[0])
    if min_reads < 1:
        print(f'Using relative threshold per sample: {min_reads} ({min_reads * 100}%)')
        relative = True
    else:
        print(f'Using absoulte threshold per sample: {min_reads}')
        relative = False
    mode = settings_df[settings_df['Category'] == 'mode']['Variable'].values.tolist()[0]

    # Parse files
    for file in sorted(swarm_files):
        sample = file.name.replace('_clusters_nochimera.fasta', '')
        with open(file) as handle:
            for record in SeqIO.parse(handle, "fasta"):
                # Find the "size=" annotation (its position differs between centroid and consensus headers)
                size = 1
                for field in record.description.replace(' ', ';').split(';'):
                    if field.startswith('size='):
                        size = int(field.replace('size=', ''))
                # Same hash as in APSCALE: SHA3-256 of the upper-case sequence
                seq = str(record.seq).upper()
                hash = hashlib.sha3_256(seq.encode("ascii")).hexdigest()
                data[hash][sample] += size
                seq_dict[hash] = seq

    if len(data) == 0:
        print(f'{datetime.now():%H:%M:%S} - Error: No sequences were found in "5_clustering_denoising/data"! Cannot build the read table.')
        return

    # Create and prepare DataFrame
    df = pd.DataFrame.from_dict(data, orient='index').fillna(0).astype(int)
    df.insert(0, "sequence", df.index.map(seq_dict))

    # Filter low-abundance counts
    sample_cols = df.columns.difference(['sequence'])
    reads_before_dict = {i:df[i].sum() for i in sample_cols}
    total_reads_before = df[sample_cols].sum().sum()
    n_swarms_before = len(df)

    # apply read filter
    cutoff_dict = {}
    if relative:  # relative cutoff, expects fraction (e.g. 0.0001 for 0.01%)
        for col in sample_cols:
            total = df[col].sum()
            if total > 0:
                # compute absolute cutoff in reads for this sample
                abs_cutoff = int(total * min_reads)
                cutoff_dict[col] = abs_cutoff
                df[col] = df[col].where(df[col] >= abs_cutoff, 0)
    else:  # absolute cutoff
        abs_cutoff = int(min_reads)
        for col in sample_cols:
            cutoff_dict[col] = abs_cutoff
            df[col] = df[col].where(df[col] >= abs_cutoff, 0)

    # Filter low-abundance ESVs
    df.index.name = "hash"
    df.reset_index(inplace=True)
    df['sum'] = df[sample_cols].sum(axis=1)
    df = df[df['sum'] != 0]
    df['sum'] = df[sample_cols].sum(axis=1)
    # Same order as in APSCALE: most reads first, ties by hash
    df = df.sort_values(['sum', 'hash'], ascending=[False, True])

    # Print discard reads
    reads_after_dict = {i:df[i].sum() for i in sample_cols}
    for sample in sample_cols:
        r0 = reads_before_dict[sample]
        r1 = reads_after_dict[sample]
        if r0 == 0:
            perc = 0
        else:
            perc = round(100 - (r0 - r1) / r0 * 100, 2)
        cutoff = cutoff_dict.get(sample, 0)
        print(f'{datetime.now():%H:%M:%S} - {sample}: {r0:,} -> {r1:,} reads ({perc}%) (cutoff={cutoff})')

    # Calculate stats
    total_reads_after = df['sum'].sum()
    removed = total_reads_before - total_reads_after
    n_swarms = len(df)
    swarms_discarded = n_swarms_before - n_swarms
    print(f'{datetime.now():%H:%M:%S} - Final read table contains {n_swarms:,} {mode} accounting for {total_reads_after:,} reads.')
    print(f'{datetime.now():%H:%M:%S} - Discarded {swarms_discarded:,} {mode} accounting for {removed:,} reads (<= {min_reads} reads).')

    # Final clean-up
    df.drop(columns='sum', inplace=True)

    # insert empty files
    for file in sorted(swarm_files):
        sample = file.name.replace('_clusters_nochimera.fasta', '')
        if sample not in list(df.columns):
            df[sample] = [0] * len(df)

    # Collect name of the project
    project_name = project_folder.name.replace('_apscale_nanopore', '')

    # Write to files (columns as in APSCALE: hash, sequence, samples)
    # Excel only for less than 1,000,000 sequences (as in APSCALE), parquet always
    if df.shape[0] < 1000000:
        excel_file = project_folder.joinpath('6_read_table', f'{project_name}_read_table.xlsx')
        df.to_excel(excel_file, index=False)
    parquet_file = project_folder.joinpath('6_read_table', f'{project_name}_read_table.parquet.snappy')
    df.to_parquet(parquet_file, compression='snappy')

    # Write sequences to fasta
    fasta_file = project_folder.joinpath('6_read_table', 'data', f'{project_name}_reads.fasta')
    with open(fasta_file, "w") as output_handle:
        for hash, seq in df[['hash', 'sequence']].values.tolist():
            record = SeqRecord(Seq(seq), id=hash, description='')
            SeqIO.write(record, output_handle, "fasta")

def apscale_taxonomic_assignment(project_folder, settings_df):
    # Define files
    project_name = project_folder.name.replace('_apscale_nanopore', '')
    fasta_file = project_folder.joinpath('6_read_table', 'data', f'{project_name}_reads.fasta')
    results_folder = project_folder.joinpath('7_taxonomic_assignment', project_name)

    # Collect variables
    run_blastn = settings_df[settings_df['Category'] == 'apscale blast']['Variable'].values.tolist()[0]
    blastn_db = settings_df[settings_df['Category'] == 'apscale db']['Variable'].values.tolist()[0]
    task = settings_df[settings_df['Category'] == 'task']['Variable'].values.tolist()[0]

    # Run apscale blast
    if run_blastn == 'Yes':
        # Check the input files first
        if not fasta_file.exists():
            print(f'{datetime.now():%H:%M:%S} - Error: Cannot find "{fasta_file.name}"! Please build the read table first.')
            return
        if str(blastn_db).strip() == '' or not Path(str(blastn_db)).exists():
            print(f'{datetime.now():%H:%M:%S} - Error: Cannot find the database "{blastn_db}"!')
            print(f'{datetime.now():%H:%M:%S} - Please enter the path to your APSCALE database as "apscale db" in the settings file (or select it in the GUI).')
            return

        # Remove old results
        if results_folder.exists():
            shutil.rmtree(results_folder)
        os.makedirs(results_folder, exist_ok=True)

        # APSCALE-blast (v3) is run with its command line interface, same as in APSCALE-GUI.
        # All other options use the APSCALE-blast defaults (e.g. the database thresholds of db_thresholds.xlsx, if available)
        cpu_count = check_cpu_count(settings_df[settings_df['Category'] == 'cpu count']['Variable'].values.tolist()[0])
        command = [sys.executable, '-m', 'apscale_blast',
                   '-db', str(blastn_db),
                   '-q', str(fasta_file),
                   '-o', str(results_folder),
                   '-task', str(task),
                   '-n_cores', str(cpu_count)]
        print(' '.join(command))
        try:
            subprocess.run(command)
        except Exception as e:
            print(f"{datetime.now():%H:%M:%S} - Error: APSCALE-blast failed: {e}")
            return

def create_taxon_table(project_folder, taxonomy_table_file=None, table_name=None):
    # Taxon table for TaxonTableTools2 (TTT): the read table and the taxonomy table merged into one file,
    # exactly as TTT does it ("Create Taxon Table", import format "APSCALE"). Saved as 9_results/<name>_TTT.xlsx
    project_name = project_folder.name.replace('_apscale_nanopore', '')
    read_table_file = project_folder.joinpath('6_read_table', f'{project_name}_read_table.parquet.snappy')
    if taxonomy_table_file is None:
        taxonomy_table_file = project_folder.joinpath('7_taxonomic_assignment', project_name, f'{project_name}_taxonomy.xlsx')
    if table_name is None:
        table_name = project_name
    if not read_table_file.exists() or not Path(taxonomy_table_file).exists():
        print(f'{datetime.now():%H:%M:%S} - No taxon table created (it needs the read table and the taxonomic assignment).')
        return

    read_table_df = pd.read_parquet(read_table_file)
    taxonomy_table_df = pd.read_excel(taxonomy_table_file)

    # Verify the tables (as in TTT)
    expected_columns = ["unique ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Similarity", "E-value", "Flag", "Ambiguous taxa", "Status"]
    missing = [col for col in expected_columns if col not in taxonomy_table_df.columns]
    if missing:
        print(f'{datetime.now():%H:%M:%S} - Error: No taxon table created, the taxonomy table has no column(s) {", ".join(missing)}.')
        return
    if sorted(read_table_df['hash'].values.tolist()) != sorted(taxonomy_table_df['unique ID'].values.tolist()):
        print(f'{datetime.now():%H:%M:%S} - Error: No taxon table created, the hashes of the read table and the taxonomy table do not match. '
              'Please run the taxonomic assignment again (e.g. after the read table was created again).')
        return

    # "Taxon Table" sheet: taxonomy, sequence and reads per sample
    col = read_table_df.pop('sequence')
    read_table_df.insert(1, 'sequence', col)
    merged_df = taxonomy_table_df.merge(read_table_df, left_on='unique ID', right_on='hash', how='inner').drop(columns=['hash'])
    merged_df = merged_df.rename(columns={'unique ID': 'Hash', 'sequence': 'Seq', 'evalue': 'Evalue'})

    # "Metadata Table" sheet: one row per sample (the sample name is split at "_")
    samples = merged_df.columns.tolist()[merged_df.columns.tolist().index('Seq') + 1:]
    metadata_df = pd.DataFrame([[i] + i.split('_') for i in samples])
    metadata_df = metadata_df.rename(columns={0: 'Samples'})
    metadata_df.insert(loc=1, column='Date', value='')
    metadata_df.insert(loc=1, column='Longitude', value='')
    metadata_df.insert(loc=1, column='Latitude', value='')

    results_folder = project_folder.joinpath('9_results')
    os.makedirs(results_folder, exist_ok=True)
    output_file = results_folder.joinpath(f'{table_name}_TTT.xlsx')
    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        merged_df.to_excel(writer, sheet_name='Taxon Table', index=False)
        metadata_df.to_excel(writer, sheet_name='Metadata Table', index=False)
    print(f'{datetime.now():%H:%M:%S} - Saved the taxon table for TaxonTableTools2: {output_file}')
    return output_file

def create_report(project_folder):
    # collect information
    project_name = project_folder.name.replace('_apscale_nanopore', '')
    read_table_file = project_folder.joinpath('6_read_table', f'{project_name}_read_table.parquet.snappy')
    taxonomy_table_file = project_folder.joinpath('7_taxonomic_assignment', project_name, f'{project_name}_taxonomy.xlsx')

    # create folder to store batch results
    report_folder = project_folder.joinpath('8_nanopore_report') / 'main'
    os.makedirs(report_folder, exist_ok=True)

    # The report only needs the read table (the taxonomic assignment is optional)
    if read_table_file.exists():
        read_table_df = pd.read_parquet(read_table_file).fillna('')
        samples = read_table_df.columns.tolist()[2:]
        n_reads, n_groups = {}, {}
        for sample in samples:
            sub_df = read_table_df[sample]
            n_reads[sample] = sub_df.sum()
            n_groups[sample] = len(sub_df[sub_df != 0])

        # 1. Bar plot: Total reads per sample
        fig_reads = go.Figure()
        fig_reads.add_trace(go.Bar(
            x=list(n_reads.keys()),
            y=list(n_reads.values()),
            text=[f"{v:,}" for v in n_reads.values()],  # add labels with commas
            textposition="outside"
        ))
        fig_reads.update_layout(
            title="Total Reads per Sample",
            xaxis_title="Sample",
            yaxis_title="Total Reads",
            xaxis_tickangle=-45,
            bargap=0.4,
            height = 500,
            template="simple_white"
        )
        fig_reads.update_xaxes(dtick='linear')
        output_file = report_folder / Path(project_name + '_reads_per_sample.html')
        fig_reads.write_html(output_file)

        # 2. Bar plot: Number of detected groups per sample
        fig_groups = go.Figure()
        fig_groups.add_trace(go.Bar(
            x=list(n_groups.keys()),
            y=list(n_groups.values()),
            text=list(n_groups.values()),
            textposition="outside",
            marker_color="indianred"
        ))
        fig_groups.update_layout(
            title="Number of Groups per Sample",
            xaxis_title="Sample",
            yaxis_title="Detected Groups",
            xaxis_tickangle=-45,
            bargap=0.4,
            height=500,
            template="simple_white"
        )
        fig_groups.update_xaxes(dtick='linear')
        output_file = report_folder / Path(project_name + '_groups_per_sample.html')
        fig_groups.write_html(output_file)

        # 3. Scatter: Groups vs Reads (richness vs depth)
        fig_scatter = px.scatter(
            x=list(n_reads.values()),
            y=list(n_groups.values()),
            text=list(n_reads.keys()),
            labels={"x": "Total Reads", "y": "Detected Groups"},
            title="Groups vs. Sequencing Depth"
        )
        fig_scatter.update_traces(textposition="top center")
        fig_scatter.update_layout(template="simple_white", height=500)
        fig_scatter.update_yaxes(rangemode='tozero')
        fig_scatter.update_xaxes(rangemode='tozero')
        output_file = report_folder / Path(project_name + '_groups_vs_sequencing_depth.html')
        fig_scatter.write_html(output_file)

########################################################################################################################
# Start the GUI (same as APSCALE-GUI and TaxonTableTools2):
#   apscale_nanopore gui            -> APSCALE-Nanopore opens in its own window (closing the window stops APSCALE-Nanopore)
#   apscale_nanopore gui dark       -> the same in dark mode
#   apscale_nanopore gui --browser  -> APSCALE-Nanopore opens in the web browser (e.g. on a server); stop it with CTRL + C
#   apscale_nanopore --shortcut     -> creates a shortcut on the Desktop (start APSCALE-Nanopore with a double-click, see apscale_nanopore_shortcut.py)

def free_port():
    # A free port on this computer (several APSCALE-Nanopore windows can be open at the same time)
    with socket.socket() as s:
        s.bind(('localhost', 0))
        return s.getsockname()[1]

def wait_for_server(url, process, timeout=120):
    # Wait until Streamlit answers (or stopped with an error)
    start = time.time()
    while time.time() - start < timeout:
        if process.poll() is not None:
            return False
        try:
            urllib.request.urlopen(f'{url}/_stcore/health', timeout=2)
            return True
        except Exception:
            time.sleep(0.5)
    return False

def stop_server(process):
    # Stop the Streamlit server (first politely, then forced)
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()

def webview2_installed():
    # Windows: the own window needs the Microsoft Edge WebView2 Runtime.
    # It is missing e.g. in Windows Sandbox (Windows 10 and 11) and on some older Windows 10 PCs.
    # (check as recommended by Microsoft: version number of the runtime in the registry)
    import winreg
    key = r'Microsoft\EdgeUpdate\Clients\{F3017226-FE2A-4295-8BDF-00C3A9A7E4C5}'
    for root, path in [(winreg.HKEY_LOCAL_MACHINE, 'SOFTWARE\\WOW6432Node\\' + key),
                       (winreg.HKEY_LOCAL_MACHINE, 'SOFTWARE\\' + key),
                       (winreg.HKEY_CURRENT_USER, 'Software\\' + key)]:
        try:
            with winreg.OpenKey(root, path) as registry_key:
                version = winreg.QueryValueEx(registry_key, 'pv')[0]
                if version and version != '0.0.0.0':
                    return True
        except OSError:
            pass
    return False

def open_window(url):
    # The APSCALE-Nanopore window (runs as its own process, started by start_gui)
    try:
        import webview
    except ImportError:
        print('pywebview is not installed (pip install pywebview).')
        sys.exit(2)
    if os.name == 'nt' and not webview2_installed():
        # without WebView2 the window cannot be opened: the program opens in the web browser instead (see main)
        print('The Microsoft Edge WebView2 Runtime is not installed (needed for the own window).')
        print('To get the own window, install it from https://developer.microsoft.com/microsoft-edge/webview2/ ("Evergreen Bootstrapper").')
        sys.exit(3)
    webview.settings['ALLOW_DOWNLOADS'] = True # e.g. "Download plot as png" in the plot toolbar

    # Program icon and name in the Dock / taskbar (instead of the Python logo)
    icon_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons')
    icon = os.path.join(icon_folder, 'apscale_nanopore_icon.ico' if os.name == 'nt' else 'apscale_nanopore_icon.png')
    if os.name == 'nt':
        # Windows: an own taskbar entry for APSCALE-Nanopore (otherwise it is grouped with Python)
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('APSCALE-Nanopore')
    if sys.platform == 'darwin':
        # macOS: "APSCALE-Nanopore" instead of "Python" in the menu bar
        try:
            from Foundation import NSBundle
            info = NSBundle.mainBundle().localizedInfoDictionary() or NSBundle.mainBundle().infoDictionary()
            info['CFBundleName'] = 'APSCALE-Nanopore'
        except Exception:
            pass

    webview.create_window('APSCALE-Nanopore', url, width=1500, height=950, min_size=(900, 600))
    webview.start(icon=icon)
    sys.exit(0)

def start_gui(theme, browser_mode):
    # Started with a double-click (no terminal): messages are written to a log file instead
    log = None
    if sys.stdout is None:
        log_folder = os.path.join(os.path.expanduser('~'), '.apscale_nanopore')
        os.makedirs(log_folder, exist_ok=True)
        log = open(os.path.join(log_folder, 'apscale_nanopore_log.txt'), 'w', buffering=1) # buffering=1: each line is written at once
        sys.stdout = sys.stderr = log

    script_dir = os.path.dirname(os.path.abspath(__file__))
    script_path = os.path.join(script_dir, 'apscale_nanopore_gui.py')
    port = free_port()
    url = f'http://localhost:{port}'
    # Started with the shortcut on Windows (pythonw.exe): run the server with python.exe (its terminal window stays hidden, see no_window).
    # Programs started by pythonw.exe have no error output. The parallel workers (joblib) need it and would crash.
    python = sys.executable
    if os.name == 'nt' and os.path.basename(python).lower() == 'pythonw.exe':
        python = os.path.join(os.path.dirname(python), 'python.exe')
    command = [python, '-m', 'streamlit', 'run', script_path,
               '--theme.base', theme,
               '--server.address', 'localhost',
               '--server.port', str(port),
               '--server.headless', 'true', # headless: Streamlit does not open a browser itself
               '--client.toolbarMode', 'minimal', # no "Deploy" button in the top right corner
               '--browser.gatherUsageStats', 'false'] # Streamlit does not send usage statistics

    # Without a terminal (e.g. started from a desktop shortcut with pythonw), Windows would open an empty terminal window for the server
    no_window = subprocess.CREATE_NO_WINDOW if os.name == 'nt' and log is not None else 0

    # 1) Start the Streamlit server in the background
    print(f'Starting APSCALE-Nanopore in {theme} mode...')
    process = subprocess.Popen(command, creationflags=no_window, stdout=log, stderr=log)
    signal.signal(signal.SIGTERM, lambda signum, frame: sys.exit(0)) # also stop the server if this launcher is ended by the system
    try:
        if not wait_for_server(url, process):
            print('APSCALE-Nanopore could not be started (see the messages above).')
            stop_server(process)
            sys.exit(1)

        # 2) Open APSCALE-Nanopore in its own window (a separate small process, see open_window)
        #    - window closed by the user -> APSCALE-Nanopore is stopped
        #    - "Quit APSCALE-Nanopore" clicked in APSCALE-Nanopore -> the window is closed
        #    - the window cannot be opened (e.g. pywebview or Linux window libraries missing) -> APSCALE-Nanopore opens in the web browser
        if not browser_mode:
            window = subprocess.Popen([sys.executable, os.path.abspath(__file__), '--window', url], creationflags=no_window, stdout=log, stderr=log)
            print('APSCALE-Nanopore opens in its own window. Close the window to stop APSCALE-Nanopore.')
            while window.poll() is None and process.poll() is None:
                time.sleep(0.5)
            if process.poll() is not None: # APSCALE-Nanopore was stopped from inside
                window.terminate()
                return
            if window.returncode == 0: # the user closed the window
                return
            print('APSCALE-Nanopore cannot open its own window (see the message above). Opening APSCALE-Nanopore in the web browser instead.')

        # 3) Browser mode: APSCALE-Nanopore runs until CTRL + C is pressed in this terminal (or "Quit APSCALE-Nanopore" is clicked)
        webbrowser.open(url)
        print(f'APSCALE-Nanopore is running at {url}')
        print('Closing the browser tab does NOT stop APSCALE-Nanopore. Press CTRL + C here (or click "Quit APSCALE-Nanopore" in APSCALE-Nanopore) to stop it.')
        process.wait()

    except KeyboardInterrupt:
        print('Exiting...')
    finally:
        stop_server(process)

def main():
    """
    APSCALE nanopore suite
    Command-line tool to process nanopore sequence data.
    """

    # The APSCALE-Nanopore window (started by start_gui as its own process)
    if len(sys.argv) == 3 and sys.argv[1] == '--window':
        open_window(sys.argv[2])

    # Create a shortcut on the Desktop
    if '--shortcut' in sys.argv:
        try:
            from apscale_nanopore.apscale_nanopore_shortcut import create_shortcut
        except ImportError:
            from apscale_nanopore_shortcut import create_shortcut
        for path in create_shortcut():
            print(f'Created: {path}')
        print('Start APSCALE-Nanopore with a double-click on the shortcut "APSCALE-Nanopore".')
        return

    # Introductory message with usage examples
    message = """
    APSCALE nanopore command line tool
    Example commands:
    $ apscale_nanopore create -p PATH/TO/PROJECT
    $ apscale_nanopore run -p PATH/TO/PROJECT
    $ apscale_nanopore qc -p PATH/TO/PROJECT
    $ apscale_nanopore import_raw_data -p PATH/TO/PROJECT
    $ apscale_nanopore gui            (own window; "gui dark" for dark mode, "gui --browser" for the web browser)
    $ apscale_nanopore --shortcut     (Desktop shortcut: start the GUI with a double-click)

    """
    print(message)

    # Initialize main parser
    parser = argparse.ArgumentParser(description='APSCALE nanopore')
    subparsers = parser.add_subparsers(dest='command', required=True)

    # === Subparser: create ===
    create_parser = subparsers.add_parser('create', help='Create a new APSCALE nanopore project.')
    create_parser.add_argument('-p', '--project', type=str, required=True, help='Path to project.')

    # === Subparser: quality control (qc) ===
    create_parser = subparsers.add_parser('qc', help='Quality control for subfolder.')
    create_parser.add_argument('-p', '--project', type=str, required=True, help='Path to project.')

    # === Subparser: run ===
    run_parser = subparsers.add_parser('run', help='Run the APSCALE nanopore pipeline.')
    # General
    run_parser.add_argument('-p', '--project', type=str, required=True, help='Path to project.')
    run_parser.add_argument('-live', '--live_calling', action='store_true', help='Scan 1_raw_data for new batches.')
    run_parser.add_argument('-sd', action='store_true', help='Skip demultiplexing.')
    # Adjust parameters on the fly
    # allowed errors index
    run_parser.add_argument('-e1', type=str, help='Overwrite: allowed index demultiplexing errors.')
    # allowed errors primer
    run_parser.add_argument('-e2', type=str, help='Overwrite: allowed primer trimming errors.')
    # minimum length
    run_parser.add_argument('-minlen', type=str, help='Overwrite: minimum length.')
    # maximum length
    run_parser.add_argument('-maxlen', type=str, help='Overwrite: maximum length.')
    # minimum quality
    run_parser.add_argument('-minq', type=str, help='Overwrite: minimum quality value.')
    # mode
    run_parser.add_argument('-mode', type=str, help="Overwrite: Clustering/denoising mode.")
    # percid
    run_parser.add_argument('-percid', type=str, help="Overwrite: Vsearch clustering percid.")
    # alpha
    run_parser.add_argument('-alpha', type=str, help="Overwrite: Vsearch denoising alpha.")
    # d
    run_parser.add_argument('-d', type=str, help="Overwrite: swarm's d value.")
    # representative
    run_parser.add_argument('-rep', type=str, help="Overwrite: clustering representative value.")
    # minimum reads
    run_parser.add_argument('-minreads', type=str, help="Overwrite: Read filter threshold.")
    # STEPS
    run_parser.add_argument('-step', type=str, help="Select step to re-run individually. "
                                                    "1:Index demultiplexing, 2:Primer trimming, "
                                                    "3:Quality filtering, 4:Clustering/denoising, "
                                                    "5:Read table, 6:Tax. assignment ")
    run_parser.add_argument('-steps', type=str, help="Select step from which to re-run all subsequent steps. "
                                                    "1:Index demultiplexing, 2:Primer trimming, "
                                                    "3:Quality filtering, 4:Clustering/denoising, "
                                                    "5:Read table, 6:Tax. assignment ")
    # === Subparser: gui ===
    gui_parser = subparsers.add_parser('gui', help='Open Graphical User Interface.')
    gui_parser.add_argument('theme', nargs='?', default='light', choices=['light', 'dark'], help='Light or dark mode. [Default: light]')
    gui_parser.add_argument('--browser', action='store_true', help='Open the GUI in the web browser instead of its own window (e.g. on a server).')

    # === Subparser: import_raw_data ===
    import_raw_data_parser = subparsers.add_parser('import_raw_data', help='Load all files from the raw data folder in the demultiplexing sheet.')
    import_raw_data_parser.add_argument('-p', '--project', type=str, required=True, help='Path to project.')

    # Parse arguments
    args = parser.parse_args()

    if args.command == 'gui':
        start_gui(args.theme, args.browser)

    # Create project
    if args.command == 'create':
        project_folder = Path(str(Path(args.project)) + '_apscale_nanopore')
        project_name = project_folder.name.replace('_apscale_nanopore', '')
        # Do not overwrite the settings file of an existing project
        if project_folder.exists():
            print(f'{datetime.now().strftime("%H:%M:%S")} - Error: The project "{project_folder.name}" already exists!')
            return
        create_project(project_folder, project_name)

    ## Load samples
    if args.command == 'import_raw_data':
        project_folder = Path(args.project)
        project_name = project_folder.name.replace('_apscale_nanopore', '')
        settings_file = project_folder.joinpath(project_name + '_settings.xlsx')
        # Load settings dataframe
        if settings_file.exists():
            print('')
            print(f'{datetime.now().strftime("%H:%M:%S")} - Detected all .fastq files in the raw data folder and added them to the Demultiplexing sheet.')
            demultiplexing_df = pd.read_excel(settings_file, sheet_name='Demultiplexing')
            import_raw_data(project_folder, settings_file, demultiplexing_df)
            print(f'{datetime.now().strftime("%H:%M:%S")} - Update complete. Please review and adjust the Demultiplexing sheet as needed.')
            open_file(settings_file)
            print('')
        else:
            print(settings_file)
            print(f'{datetime.now().strftime("%H:%M:%S")} - Error: Cannot find settings file!')
            print('')

    if args.command == 'qc':
        print('Select for folder quality control: ')
        print('1: "1_raw_data/data"')
        print('2: "2_index_demultiplexing/data"')
        print('3: "3_primer_trimming/data"')
        res = input('Your choice: ')
        folder = {'1': "1_raw_data", '2': "2_index_demultiplexing", '3': "3_primer_trimming"}
        if res not in folder.keys():
            print('Please select a suitable folder!')
            return
        sub_folder = folder[res]
        project_folder = Path(args.project)
        quality_report(project_folder, sub_folder)

    # Run apscale
    if args.command == 'run':

        # Collect step information
        all_steps = {"1": "Index demultiplexing", "2": "Primer trimming",
                     "3": "Quality filtering", "4": "Clustering/denoising", "5": "Read table", "6": "Tax. assignment"}
        if (args.step and args.step not in all_steps) or (args.steps and args.steps not in all_steps):
            print('Error: Please choose a suitable step index (1-6)!')
            return
        if args.step:
            steps = [all_steps[str(args.step)]]
        elif args.steps:
            steps = [all_steps[str(i)] for i in range(int(args.steps), 7)]
        else:
            steps = list(all_steps.values())

        # Check dependencies
        check_dependencies()

        # Define folders and files
        project_folder = Path(args.project)
        project_name = project_folder.name.replace('_apscale_nanopore', '')
        settings_file = project_folder.joinpath(project_name + '_settings.xlsx')

        # Load settings dataframe
        if settings_file.exists():
            settings_df = pd.read_excel(settings_file, sheet_name='Settings').fillna('')
            demultiplexing_df = pd.read_excel(settings_file, sheet_name='Demultiplexing').fillna('')

            # Check if argument require to be adjusted
            # allowed errors index
            if args.e1:
                index = settings_df[settings_df['Category'] == 'allowed errors index'].index[0]
                settings_df.loc[index, 'Variable'] = args.e1
                print(f'Adjusted value: Number of allowed index errors: {args.e1}')
            # allowed errors primer
            if args.e2:
                index = settings_df[settings_df['Category'] == 'allowed errors primer'].index[0]
                settings_df.loc[index, 'Variable'] = args.e2
                print(f'Adjusted value: Number of allowed primer errors: {args.e2}')
            # minimum length (stored per sample in the Demultiplexing sheet: overwrite for all samples)
            if args.minlen:
                demultiplexing_df['Minimum length'] = args.minlen
                print(f'Adjusted value: Minimum length (all samples): {args.minlen}')
            # maximum length (stored per sample in the Demultiplexing sheet: overwrite for all samples)
            if args.maxlen:
                demultiplexing_df['Maximum length'] = args.maxlen
                print(f'Adjusted value: Maximum length (all samples): {args.maxlen}')
            # minimum quality
            if args.minq:
                index = settings_df[settings_df['Category'] == 'minimum quality'].index[0]
                settings_df.loc[index, 'Variable'] = args.minq
                print(f'Adjusted value: Minimum mean PHRED quality: {args.minq}')
            # mode
            if args.mode:
                index = settings_df[settings_df['Category'] == 'mode'].index[0]
                settings_df.loc[index, 'Variable'] = args.mode
                print(f"Adjusted value: Clustering/denoising mode: {args.mode}")
            # percid
            if args.percid:
                index = settings_df[settings_df['Category'] == 'percid'].index[0]
                settings_df.loc[index, 'Variable'] = args.percid
                print(f"Adjusted value: Vsearch clustering percid value: {args.percid}")
            # alpha
            if args.alpha:
                index = settings_df[settings_df['Category'] == 'alpha'].index[0]
                settings_df.loc[index, 'Variable'] = args.alpha
                print(f"Adjusted value: Vsearch denoising alpha value: {args.alpha}")
            # d
            if args.d:
                index = settings_df[settings_df['Category'] == 'd'].index[0]
                settings_df.loc[index, 'Variable'] = args.d
                print(f"Adjusted value: Swarm's d value: {args.d}")
            # representative
            if args.rep:
                index = settings_df[settings_df['Category'] == 'representative'].index[0]
                settings_df.loc[index, 'Variable'] = args.rep
                print(f"Adjusted value: Clustering representative value: {args.rep}")
            # minimum reads
            if args.minreads:
                index = settings_df[settings_df['Category'] == 'minimum reads'].index[0]
                settings_df.loc[index, 'Variable'] = args.minreads
                print(f"Adjusted value: Read filter threshold: {args.minreads}")
            print('')

            # =======# Live processing #=======#
            if args.live_calling == True:
                apscale_nanopore_watch_folder(project_folder, settings_df, demultiplexing_df, steps, args.sd)
            else:
                apscale_nanopore(project_folder, settings_df, demultiplexing_df, steps, args.sd)

        else:
            print(settings_file)
            print('Error: Cannot find settings file!')

if __name__ == "__main__":
    main()