import os
import shutil
import signal
import time
import re
import codecs
import tempfile
import streamlit as st
import importlib
from update_checker import update_check
from update_checker import UpdateChecker
from pathlib import Path
import glob
import pandas as pd
import subprocess
import multiprocessing
import platform
from ete3 import NCBITaxa
import webbrowser
import importlib.util
import glob, datetime, os
import pandas as pd
import numpy as np
from playwright.sync_api import sync_playwright
import zipfile
import importlib.metadata
import subprocess
import asyncio
import sys

# Apscale nanopore
from apscale_nanopore.__main__ import apscale_nanopore
from apscale_nanopore.__main__ import import_raw_data
from apscale_nanopore.__main__ import quality_report
from apscale_nanopore.__main__ import create_taxon_table
from apscale_nanopore.__main__ import project_folders, data_folders
# Desktop shortcut to start APSCALE-Nanopore with a double-click (file apscale_nanopore_shortcut.py in the same folder)
from apscale_nanopore import apscale_nanopore_shortcut
# Simulated test datasets (Badread)
from apscale_nanopore import simulate_datasets
import io

# Apscale blast
from apscale_blast.a_blastn import main as a_blastn
from apscale_blast.b_filter import main as b_filter
from apscale_blast.__main__ import organism_filter as organism_filter


# help texts
n_cores_help = """
    All settings required by Apscale are configured within the project’s settings file. Each processing step has its
    own sheet in the document. The first tab you’ll see when opening the settings file is "0_general_settings". In this
    tab, you can define how many CPU cores Apscale should use for processing. By default, it uses the total number of
    available cores minus two.
  """

compression_level_help = """
    You can also set the gzip compression level here. Apscale compresses all output files to conserve disk space. The
    default compression level is 6, which is suitable for most use cases. If you need to save more space, you can
    increase it to 9—this will produce smaller files but may slow down processing.
  """

b_pe_merging_help = """
The first step performed by Apscale is merging paired-end reads using vsearch. The default settings are fairly relaxed
to merge the largest possible portion of reads, as quality filtering is handled in later steps.
                    """

c_primer_trimming_help = """
The next step performed by Apscale is primer trimming, which removes the primers used for target amplification since
they do not contain biologically relevant information.
                    """

d_quality_filtering_help = """
After primer trimming, Apscale performs quality filtering. This step filters out reads with an expected error higher
than the threshold defined in the settings, as well as sequences whose lengths fall outside the specified target range.
Typically, we use a tolerance of ±10 bases around the target length to allow for some biological variation while
removing artifacts such as primer dimers.
                    """

e_dereplication_help = """
Before running the modular workflow, the reads from all samples must be dereplicated. This step does not alter the data
itself but optimizes how it is stored. The output is a FASTA file containing all unique sequences with size annotations (e.g., >seq_1;size=100).
                    """

f_denoising_help = """
The denoising module performs sequence denoising using vsearch, processing each sample file individually. Pooling is
intentionally avoided to ensure that the resulting sequences remain independent of the overall dataset size. This
design choice guarantees that previously processed data remains unaffected when new samples are added and the project
is reanalyzed. During denoising, Apscale automatically assigns unique identifiers to each sequence using the SHA3-256
hashing algorithm.
                    """

f_denoising_threshold_help = """
Several threshold types are available to control which reads are considered for denoising.  By default, an absolute
threshold is applied (minsize = 4), meaning that only sequences with an abundance of four or more are retained —
effectively removing a substantial amount of low-abundance noise.  Alternatively, a relative threshold can be used to
retain only those sequences that represent a defined percentage of the sample’s total read count (e.g., 0.01%). Since
both absolute and relative thresholds are inherently arbitrary, we introduced a third option in version 4.0.0: power
law–based filtering. Read abundance distributions typically follow a power law, where a few sequences are highly
abundant (true biological signals) and many are rare (a mixture of real low-abundance taxa, sequencing noise, and
PCR artifacts). This filtering method fits a power law model to each sample’s read distribution and sets the threshold
at the point where the observed distribution deviates from the expected power law curve. The underlying assumption is
that this inflection marks a shift in the signal-to-noise ratio, with noise becoming dominant. This approach results
in a data-driven, rather than arbitrary, threshold for denoising.
                    """

g_swarm_clustering_help = """
Alternatively, files can be clustered individually using the Swarm algorithm with d=1 and the fastidious option enabled
by default (see https://github.com/torognes/swarm for details). We consider Swarm clustering as an alternative to denoising; when retaining
only the chosen centroid sequences, the results are generally quite similar. Additionally, the output from the
denoising module can be further clustered with Swarm if desired.
                    """

j_generate_read_table_help = """
This module generates the read table and performs threshold-based sequence grouping, similar to classical OTU
clustering. Apscale always outputs both sequences (ESVs) and sequence groups (OTUs). The read table is saved in
Parquet format and, if the dataset contains fewer than 1,000,000 distinct sequences, also in Excel format. Additionally,
this module creates a “read data store,” a DuckDB (https://duckdb.org/) database that contains comprehensive
information about sequences, groups, samples, and read counts. The read data store efficiently handles even very
large datasets—potentially billions of sequences—at high speed, without requiring the entire dataset to be loaded into
memory. This makes it especially useful for scaling up analyses.
                    """

def get_package_versions_disp(pkg):
    try:
        version = importlib.metadata.version(pkg)
        return version
    except importlib.metadata.PackageNotFoundError:
        return

def check_dependencies(tools=["cutadapt", "vsearch", "swarm", "blastn"]):
    missing = []
    for tool in tools:
        if shutil.which(tool) is None:
            missing.append(tool)
    if missing:
        missing_tools = ', '.join(missing)
        if len(missing) == 1:
            st.error(f'WARNING: The following tool is missing: **{missing_tools}**')
        else:
            st.error(f'WARNING: The following tools are missing: **{missing_tools}**')
        st.warning('⚠️ Please install all required tools, either manually or by running the [installer](https://github.com/TillMacher/metabarcoding101/raw/main/env_installers.zip) again.')

def check_package_update(package_name):
    # Get the currently installed version
    try:
        installed_version = importlib.metadata.version(package_name)
    except importlib.metadata.PackageNotFoundError:
        print(f"{package_name} is not installed.")
        return

    # Check for updates
    res = update_check(package_name, installed_version)
    return res

# Windows: start command-line programs (e.g. "vsearch --version") without a terminal window popping up
# (happens when the GUI was started without a terminal, e.g. with the desktop shortcut)
NO_WINDOW = subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0

def get_package_versions():
    packages = ["apscale_nanopore", "apscale_blast", "cutadapt"]

    for pkg in packages:
        try:
            version = importlib.metadata.version(pkg)
            st.write(f"{pkg}: {version}")
        except importlib.metadata.PackageNotFoundError:
            st.write(f"{pkg}: not installed")

    for tool in ['vsearch', 'swarm']:
        try:
            result = subprocess.run([tool, "--version"], capture_output=True, text=True, check=True, creationflags=NO_WINDOW)
            version = result.stderr.strip().split('\n')[0]
            st.write(f"{tool}: {version}")
        except:
            st.write(f"{tool}: not installed")

    try:
        result = subprocess.run(["blastn", "-version"], capture_output=True, text=True, check=True, creationflags=NO_WINDOW)
        version = result.stdout.strip().split('\n')[0]
        st.write(version)
    except:
        st.write(f"blastn: not installed")

def select_folder(start_folder):
    # Open the folder selection window of the computer. Returns the path of the folder ('' if nothing was selected).
    # The window runs as an own small process, because it cannot be opened from inside Streamlit.
    start_folder = str(start_folder) if os.path.isdir(start_folder) else str(Path.home())
    if platform.system() == "Darwin":  # macOS
        cmd = ['osascript', '-e', 'on run argv', '-e', 'tell me to activate',
               '-e', 'POSIX path of (choose folder with prompt "Select your projects folder" default location (POSIX file (item 1 of argv)))',
               '-e', 'end run', start_folder]
    else:  # Windows and Linux
        code = ('import sys, tkinter; from tkinter import filedialog; window = tkinter.Tk(); window.withdraw(); window.attributes("-topmost", True); '
                'print(filedialog.askdirectory(parent=window, title="Select your projects folder", initialdir=sys.argv[1]) or "")')
        cmd = [sys.executable, '-X', 'utf8', '-c', code, start_folder]
    no_window = subprocess.CREATE_NO_WINDOW if platform.system() == "Windows" else 0  # do not show an empty terminal window
    result = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', creationflags=no_window)

    # -128: "Cancel" was clicked (macOS)
    if result.returncode != 0 and '-128' not in result.stderr:
        print(result.stderr)
        st.error('The folder selection could not be opened. Please enter the path in the text field instead.')
    return result.stdout.strip()

def list_folders(folder):
    # All folders in a folder (empty list if the folder cannot be read)
    try:
        return [folder / name for name in sorted(os.listdir(folder)) if not name.startswith('.') and os.path.isdir(folder / name)]
    except OSError:
        return []

def is_apscale_project(folder):
    # APSCALE projects contain "01_raw_data", APSCALE-Nanopore projects contain "1_raw_data"
    return os.path.isdir(folder / '01_raw_data') or os.path.isdir(folder / '1_raw_data')

def find_projects_folder(folder):
    # Users select all kinds of folders: find the projects folder that belongs to the selected folder.
    # Returns a list of possible projects folders and the project that was selected (or None)
    shared_folders = ['APSCALE_databases', 'APSCALE_tagging_schemes', 'APSCALE_primersets']

    # 1) A project, one of the shared folders, "TTT_projects" or a folder inside of them was selected: go up
    for f in [folder, *folder.parents]:
        if is_apscale_project(f):
            return [f.parent], f
        if f.name in shared_folders + ['TTT_projects']:
            folder = f.parent
            break

    # 2) The projects folder itself was selected
    def is_projects_folder(f):
        return f.name == 'APSCALE_projects' or any(os.path.isdir(f / name) for name in shared_folders)
    if is_projects_folder(folder):
        return [folder], None

    # 3) The folder above was selected (e.g. the Desktop): look one level deeper
    subfolders = list_folders(folder)
    candidates = [f for f in subfolders if is_projects_folder(f)]
    if any(is_apscale_project(f) for f in subfolders):
        candidates.append(folder)
    return candidates, None

def use_projects_folder(folder):
    # Use this projects folder, create the shared folders (if they are missing) and remember it for the next start
    folder = Path(folder)
    try:
        for name in ['APSCALE_databases']:
            os.makedirs(folder / name, exist_ok=True)
        user_data_txt.parent.mkdir(parents=True, exist_ok=True)
        with open(user_data_txt, 'w', encoding='utf-8') as f:
            f.write(str(folder))
    except OSError as error:
        st.error(f'This folder cannot be used, because APSCALE-Nanopore is not allowed to write files here: "{folder}" ({error})')
        return
    st.session_state['projects_folder'] = str(folder)
    st.session_state['path_to_projects'] = str(folder)
    st.session_state['possible_folders'] = []

def set_projects_folder(folder):
    # A folder was selected or typed in: find out which projects folder is meant
    folder = folder.strip().strip('"\'')
    if folder == '':
        return
    folder = Path(folder).expanduser()
    if folder.is_file():
        folder = folder.parent
    st.session_state['path_to_projects'] = str(folder)
    st.session_state['projects_folder'] = ''
    st.session_state['possible_folders'] = []
    st.session_state['folder_message'] = ''
    if not os.path.isdir(folder):
        return

    possible_folders, project = find_projects_folder(folder)
    if len(possible_folders) == 1:
        use_projects_folder(possible_folders[0])
        if possible_folders[0] != folder:
            st.session_state['folder_message'] = f'You selected "{folder.name}". Your projects folder is "{possible_folders[0].name}", so this one is used.'
    else:
        st.session_state['possible_folders'] = [str(f) for f in possible_folders]

    # A project was selected: make it the active project
    if project is not None:
        if os.path.isdir(project / '01_raw_data'):
            st.session_state['folder_message'] = f'"{project.name}" is an APSCALE (Illumina) project. Please open it with APSCALE-GUI.'
        elif '_apscale_nanopore' not in project.name:
            st.session_state['folder_message'] = f'The project "{project.name}" is not shown, because its name must end with "_apscale_nanopore". Please rename the folder.'
        else:
            st.session_state['active_project'] = project

def open_folder(folder_path):
    # Get the current operating system
    current_os = platform.system()

    # Open the folder based on the OS
    try:
        if current_os == "Windows":
            subprocess.Popen(f'explorer "{folder_path}"')
        elif current_os == "Darwin":  # macOS
            subprocess.Popen(['open', folder_path])
        else:  # Linux
            subprocess.Popen(['xdg-open', folder_path])
    except Exception as e:
        print(f"Failed to open folder: {e}")

def open_file(path: Path):
    path = str(path)
    if platform.system() == "Darwin":
        subprocess.run(["open", path])
    elif platform.system() == "Windows":
        os.startfile(path)
    else:
        subprocess.run(["xdg-open", path])

def create_project(project_folder, project_name, is_demultiplexed):
    """Create project folder structure and copy default settings file."""

    # Create the subfolders (the same as "apscale_nanopore create": a "data" folder only where it is used)
    for folder in project_folders:
        if folder in data_folders:
            (project_folder / folder / 'data').mkdir(parents=True, exist_ok=True)
        else:
            (project_folder / folder).mkdir(parents=True, exist_ok=True)

    # Decide which default settings to use
    if is_demultiplexed == True:
        settings_file = 'default_settings_nd.xlsx'
    else:
        settings_file = 'default_settings.xlsx'
    src_settings = Path(__file__).resolve().parent / settings_file
    dst_settings = project_folder / f"{project_name}_settings.xlsx"

    shutil.copyfile(src_settings, dst_settings)

    # Log messages
    st.info(f'Created settings file: {dst_settings.name}')
    st.info(f'Copy your data into the "1_raw_data/data" folder.')

    # Open the copied settings file
    open_file(dst_settings)

def read_settings_file(settings_xlsx, settings_df, demultiplexing_df):
    for category, variable in settings_df[['Category', 'Variable']].values.tolist():
        # Normalize variable
        if isinstance(variable, str):
            var_lower = variable.strip().lower()
            if var_lower in ["true", "false"]:  # handle booleans
                variable = var_lower == "true"
        elif pd.isna(variable):  # handle NaN
            variable = ""
        else:
            variable = str(variable)
        st.session_state[category] = variable

def update_settings_file(settings_xlsx, settings_df, demultiplexing_df):
    print('')

    # Update Settings sheet with current session state values
    for category in settings_df['Category'].values.tolist():
        index = settings_df[settings_df['Category'] == category].index[0]
        value = st.session_state[category]

        # Try to convert to int, then float, otherwise keep as is
        if isinstance(value, str):
            try:
                if '.' in value:
                    num = float(value)
                    if num.is_integer():
                        value = int(num)
                    else:
                        value = num
                else:
                    value = int(value)
            except ValueError:
                pass  # keep original string if not numeric

        settings_df.loc[index, 'Variable'] = value
        print(f'Adjusted value: {category} -> {value} (type: {type(value).__name__})')

    # Save both sheets back into the Excel file
    with pd.ExcelWriter(settings_xlsx, engine='openpyxl') as writer:
        # Ensure Demultiplexing sheet is written first
        demultiplexing_df.to_excel(writer, sheet_name='Demultiplexing', index=False)
        settings_df.to_excel(writer, sheet_name='Settings', index=False)

    st.info(f"Settings were updated and saved to {settings_xlsx.name}")

def unzip_and_remove(zip_path, extract_to=None):
    zip_path = Path(zip_path)
    if extract_to is None:
        extract_to = zip_path.with_suffix("")  # folder named after zip
    extract_to = Path(extract_to)
    extract_to.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path, 'r') as zip_ref:
        zip_ref.extractall(extract_to)

    # remove the zip after extraction
    zip_path.unlink()

    print(f"Extracted to {extract_to} and removed {zip_path.name}")
    return extract_to

def flatten_zip_files(output_dir):
    output_dir = Path(output_dir)
    # Find all .zip files inside subfolders
    zip_files = list(output_dir.rglob("*.zip"))

    for zip_file in zip_files:
        target = output_dir / zip_file.name
        # Move to output_dir, overwrite if exists
        shutil.move(str(zip_file), str(target))
        print(f"Moved {zip_file} -> {target}")

    # Optional: clean up empty subfolders
    for folder in sorted(output_dir.rglob("*"), reverse=True):
        if folder.is_dir() and not any(folder.iterdir()):
            folder.rmdir()
            print(f"Removed empty folder {folder}")

if sys.platform.startswith("win"):
    asyncio.set_event_loop_policy(asyncio.WindowsProactorEventLoopPolicy())

def download_seafile_zip(public_url, output_dir="downloads"):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    st.info("Downloading all latest database ZIP files. This may take a few minutes…")

    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        page = browser.new_page()
        page.goto(public_url)

        # Trigger the download inside the expect_download block
        with page.expect_download() as download_info:
            page.click("button:has-text('ZIP')")
        download = download_info.value

        # Save the downloaded file
        download_zip = output_dir / download.suggested_filename
        download.save_as(str(download_zip))
        st.success(f"Saved {download.suggested_filename}")
        browser.close()

    st.info('Extracting databases.')
    if download_zip.exists():
        unzip_and_remove(download_zip)
        flatten_zip_files(output_dir)

        all_zip_files = list(output_dir.glob("*.zip"))
        for zip_file in all_zip_files:
            unzip_and_remove(zip_file)

    st.success(f"Finished the extraction of {len(list(output_dir.glob('*')))} databases!")

########################################################################################################################
# Page Setup
st.set_page_config(
    page_title="APSCALE-Nanopore",
    page_icon=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons', 'apscale_nanopore_icon.png'), # icon of the browser tab
    layout="wide",
    initial_sidebar_state="expanded"
)

@st.cache_data(ttl=86400, show_spinner=False)
def get_update_messages(packages):
    # The update check needs internet: run it only once per day (cached) instead of on every click
    messages = []
    for pkg in packages:
        try:
            installed_version = importlib.metadata.version(pkg)
            checker = UpdateChecker()
            result = checker.check(package_name=pkg, package_version=installed_version)
            if result:
                print(f'\n{result}\n$ pip install --upgrade {pkg}\n')
                messages.append(f'{result}\n\n$ pip install --upgrade {pkg}')
        except Exception:
            pass # offline or package not installed via pip
    return messages

########################################################################################################################
# Live output: the analyses run as separate programs, their output is shown in the terminal (as before) and in APSCALE-Nanopore

def add_output(output, text):
    # Collect the output line by line; progress bars (tqdm) overwrite their line with "\r"
    for part in re.split(r'(\r\n|\r|\n)', text):
        if part in ('\n', '\r\n'):
            output['lines'].append('')
            output['carriage_return'] = False
        elif part == '\r':
            output['carriage_return'] = True
        elif part != '':
            if output['carriage_return']:
                output['lines'][-1] = ''
                output['carriage_return'] = False
            output['lines'][-1] += part
    del output['lines'][:-300]  # keep the last 300 lines

def output_progress(line):
    # Progress (0-1) from the last output line: tqdm progress bars ("45%|") or "12/40"
    match = re.search(r'(\d{1,3})%\|', line)
    if match:
        return min(int(match.group(1)), 100) / 100
    match = re.search(r'\b(\d+)\s*/\s*(\d+)\b', line)
    if match and 0 < int(match.group(2)) and int(match.group(1)) <= int(match.group(2)):
        return int(match.group(1)) / int(match.group(2))
    return None

def show_output(output, progress_bar, output_box, finished=False):
    # Progress bar (if the program shows one) and the last 30 lines of the output
    lines = [line for line in output['lines'] if line.strip() != '']
    last_line = lines[-1].strip() if lines else ''
    progress = output_progress(last_line)
    if not finished and progress is not None:
        progress_bar.progress(progress, text=last_line[:150])
    else:
        progress_bar.empty()
    output_box.code('\n'.join(output['lines'][-30:]), language=None)

def stop_program(process):
    # Stop a program incl. all programs it started (e.g. blastn)
    try:
        if os.name == 'nt':
            subprocess.run(['taskkill', '/T', '/F', '/PID', str(process.pid)], capture_output=True, creationflags=NO_WINDOW)
        else:
            os.killpg(process.pid, signal.SIGTERM)
    except Exception:
        process.kill()

def run_with_output(name, cmd):
    # Run a program (e.g. APSCALE-blast) and show its output live in the terminal and in APSCALE-Nanopore.
    # Returns True if it finished without errors.
    print(f'\n{datetime.datetime.now():%H:%M:%S}: Starting {name}.')
    st.info(f'Running {name}... The output is shown here and in the terminal.')
    progress_bar = st.empty()
    output_box = st.empty()

    env = dict(os.environ, PYTHONUNBUFFERED='1', PYTHONIOENCODING='utf-8')  # live output, also on Windows
    if os.name == 'nt':
        process = subprocess.Popen([str(i) for i in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                                   creationflags=subprocess.CREATE_NO_WINDOW)
    else:
        # own process group, so that stop_program also stops all programs it started
        process = subprocess.Popen([str(i) for i in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                                   start_new_session=True)

    output = {'lines': [''], 'carriage_return': False}
    decoder = codecs.getincrementaldecoder('utf-8')(errors='replace')
    last_update = 0
    try:
        while True:
            data = os.read(process.stdout.fileno(), 4096)
            if not data:
                break
            text = decoder.decode(data)
            try:
                sys.stdout.write(text)  # terminal (as before)
                sys.stdout.flush()
            except Exception:
                pass  # e.g. characters the terminal cannot show
            add_output(output, text)
            if time.time() - last_update > 0.25:  # update the GUI at most 4 times per second
                show_output(output, progress_bar, output_box)
                last_update = time.time()
        process.wait()
    finally:
        # e.g. "Stop" clicked in the top right corner or APSCALE-Nanopore closed: stop the program as well
        if process.poll() is None:
            stop_program(process)

    show_output(output, progress_bar, output_box, finished=True)
    if process.returncode == 0:
        st.success(f'Finished {name}!')
        return True
    st.error(f'{name} stopped with an error (see the output above).')
    return False

def refresh_button():
    # Streamlit only looks for new files when the page reloads: this button reloads the page
    if st.button("🔄 Refresh files and folders", key='refresh_button'):
        st.session_state.pop("_last_settings_xlsx", None)
        st.rerun()

def project_selected():
    # Pages that need a project show this hint
    if project_folder is not None:
        return True
    st.warning('Please select an APSCALE-Nanopore project in the sidebar first.')
    return False

def show_html(html_content, height):
    # st.components.v1.html is removed in newer Streamlit versions: use st.iframe if available
    if hasattr(st, 'iframe'):
        st.iframe(html_content, height=height)
    else:
        st.components.v1.html(html_content, height=height, scrolling=True)

def database_expander(available_databases):
    # Download and open the APSCALE databases (same Database Hub as APSCALE-GUI)
    with st.expander(f'🗄️ APSCALE databases ({len(available_databases)} available)', expanded=available_databases == {}):
        col1, col2, col3 = st.columns(3)
        with col1:
            if st.button('🌐 Open Database Hub', width='stretch'):
                webbrowser.open('https://seafile.rlp.net/d/c172d076de1e4c45b594/')
        with col2:
            if st.button('📥 Download All Latest Databases', width='stretch'):
                public_url = 'https://seafile.rlp.net/d/c172d076de1e4c45b594/?p=%2FLatest&mode=list'
                download_seafile_zip(public_url, database_folder)
        with col3:
            if st.button('📂 Open APSCALE database folder', width='stretch'):
                open_folder(database_folder)

########################################################################################################################
# Sidebar: Projects folder & Project selection

# These variables are used by all pages
path_to_projects = Path('.')
database_folder = Path('.')
project_folder = None
project_name = ''

with st.sidebar:
    apscale_nanopore_version = get_package_versions_disp("apscale_nanopore")
    st.markdown(f"### APSCALE-Nanopore v{apscale_nanopore_version}" if apscale_nanopore_version else "### APSCALE-Nanopore")
    for message in get_update_messages(["apscale_nanopore", "apscale_blast"]):
        st.info(message)

    #####################################
    # Projects folder (read user_data.txt)
    script_path = Path(__file__).resolve()
    user_data_txt = script_path.parent / '_user_data' / 'user_data.txt'

    default_value = ""
    if user_data_txt.exists():
        with open(user_data_txt, 'r', encoding='utf-8') as f:
            default_value = f.read().strip()  # strip removes newlines/spaces

    # First start: use the folder of the last time
    if 'projects_folder' not in st.session_state:
        st.session_state['projects_folder'] = ''
        st.session_state['path_to_projects'] = ''
        st.session_state['possible_folders'] = []
        st.session_state['folder_message'] = ''
        set_projects_folder(default_value)

    with st.expander('📂 Projects folder', expanded=st.session_state['projects_folder'] == ''):
        st.button('📂 Select projects folder', width='stretch', on_click=lambda: set_projects_folder(select_folder(st.session_state['path_to_projects'])),
                  help='The folder that contains all your projects, e.g. "APSCALE_projects". It is remembered for the next start.')
        st.text_input('Selected folder (or enter a path):', key='path_to_projects',
                      on_change=lambda: set_projects_folder(st.session_state['path_to_projects']))

    path_to_projects = Path(st.session_state['projects_folder'])
    database_folder = path_to_projects / 'APSCALE_databases'

    if st.session_state['folder_message'] != '':
        st.info(st.session_state['folder_message'])

    # No projects folder yet: tell the user what to do
    if st.session_state['projects_folder'] == '':
        selected_folder = Path(st.session_state['path_to_projects'])
        if st.session_state['path_to_projects'] == '':
            st.info('👆 Please select the folder for your projects. New here? Select any folder, e.g. your Desktop.')
        elif not os.path.isdir(selected_folder):
            st.error(f'This folder was not found: "{selected_folder}". Was it moved or renamed, or is a drive not connected?')
        elif st.session_state['possible_folders'] != []:
            st.info('There are several projects folders here. Which one do you want to use?')
            for folder in st.session_state['possible_folders']:
                st.button(f'📁 {Path(folder).name}', key=f'use_{folder}', width='stretch', on_click=use_projects_folder, args=[folder])
        else:
            st.info(f'There are no APSCALE projects in "{selected_folder.name or selected_folder}" yet. Do you want to start here?')
            st.button('➕ Create "APSCALE_projects" here', width='stretch', on_click=use_projects_folder, args=[selected_folder / 'APSCALE_projects'])
            st.caption('You already have projects? Then select the folder that contains them.')

    elif not path_to_projects.is_dir():
        st.error(f'The projects folder does not exist anymore: "{path_to_projects}"')

    else:
        if ' ' in str(path_to_projects) or not str(path_to_projects).isascii():
            st.warning('The path of this folder contains spaces or special characters (e.g. ä, é). Some programs, e.g. BLAST, cannot read it. '
                       'If you get errors, move the folder, e.g. to "C:\\APSCALE_projects" (Windows).')

        #####################################
        st.write(""" #### 🗂️ Project """)

        # Collect only folders that contain "_apscale_nanopore" in their name
        apscale_folders = [f for f in path_to_projects.iterdir() if f.is_dir() and "_apscale_nanopore" in f.name]

        if apscale_folders:
            project_folder = st.selectbox(
                "Active project:",
                sorted(apscale_folders, key=lambda p: p.name.lower()),  # sort by name only
                format_func=lambda p: p.name,
                key='active_project'
            )
            project_name = project_folder.name.replace('_apscale_nanopore', '')
        else:
            st.warning("No APSCALE-Nanopore project folders found here.")

        # Create a new project
        with st.expander('➕ Create new project'):
            st.text_input(label='Name of the new project:', key='new_project_name')
            st.selectbox("Is your data demultiplexed?", key='is_demultiplexed', options=[True, False])
            if st.button('⚙️ Create project', width='stretch'):
                if st.session_state['new_project_name'] != '':
                    new_project_name = st.session_state['new_project_name']
                    new_project_path = path_to_projects / f'{new_project_name}_apscale_nanopore'
                    if new_project_path.exists():
                        st.error('This project already exists!')
                    else:
                        create_project(new_project_path, new_project_name, st.session_state['is_demultiplexed'])
                        st.success('Created new project folder!')
                        st.rerun()
                else:
                    st.error('Please enter a valid project name!')

        if project_folder is not None:
            if st.button('📂 Open project folder', width='stretch'):
                open_folder(project_folder)

    # Quit: stops APSCALE-Nanopore completely (in its own window, the window is then closed as well)
    st.divider()
    if st.button('⏻ Quit APSCALE-Nanopore', width='stretch', help='Stops APSCALE-Nanopore. Running analyses are stopped as well.'):
        st.info('APSCALE-Nanopore was stopped. You can close this window.')
        time.sleep(1) # time to show the message
        os.kill(os.getpid(), signal.SIGTERM)

########################################################################################################################
# PAGES
########################################################################################################################

########################################################################################################################
# Home
def page_home():
    st.title('🧬 APSCALE-Nanopore')
    refresh_button()
    st.markdown('Process your Nanopore DNA metabarcoding raw data from demultiplexing to taxonomic assignment. Use the **pages in the sidebar** to navigate between the steps.')

    check_dependencies()

    if project_folder is not None:
        n_raw = len(glob.glob(str(project_folder / '1_raw_data' / 'data' / '*.fastq*')))
        n_demultiplexed = len(glob.glob(str(project_folder / '2_index_demultiplexing' / 'data' / '*.fastq*')))
        n_fasta = len(glob.glob(str(project_folder / '6_read_table' / 'data' / '*.fasta')))
        n_databases = len(glob.glob(str(database_folder / '*')))

        st.write(f"### Active project: {project_folder.name}")
        col1, col2, col3, col4 = st.columns(4)
        col1.metric('Raw files', f'{n_raw:,}')
        col2.metric('Demultiplexed files', f'{n_demultiplexed:,}')
        col3.metric('Read table FASTA files', f'{n_fasta:,}')
        col4.metric('Databases', f'{n_databases:,}')
    else:
        st.info('👈 Start by selecting your projects folder in the sidebar, then select or create a project.')

    st.markdown("""
    #### Workflow
    1. **🧬 APSCALE-Nanopore** – adjust the settings and run the raw data processing (incl. a standard taxonomic assignment).
    2. **🧭 Database Finder** and **🎯 APSCALE-BLAST** – find a suitable database and assign taxonomy with all APSCALE-blast options (optional: GBIF validation).
    3. **📈 Quality Report** and **📋 Summary Report** – check the read quality and the results per sample.
    4. **📊 Data Analysis** – continue with TaxonTableTools2 (the read table and taxonomy table have the same format as in APSCALE).
    """)

    st.write(""" #### Desktop Shortcut """)
    st.caption('Creates a shortcut "APSCALE-Nanopore" on the Desktop (Windows: also in the Start menu, macOS: also in the Applications folder). '
               'Then APSCALE-Nanopore can be started with a double-click, without a terminal.')
    if st.button('🖥️ Create Desktop Shortcut'):
        try:
            created = apscale_nanopore_shortcut.create_shortcut()
            st.success('Created: ' + ', '.join(created))
        except Exception as error:
            st.error(f'The shortcut could not be created: {error}')

    ############################################################################################################
    st.divider()
    st.markdown("## 📚 Links and Tutorials")
    col1, col2 = st.columns(2)
    with col1:
        # GitHub Projects
        with st.expander("🔗 GitHub Repositories", expanded=False):
            st.markdown("""
            - [APSCALE-Nanopore](https://github.com/TillMacher/apscale_nanopore)
            - [APSCALE-blast](https://github.com/TillMacher/apscale_blast)
            - [APSCALE-GUI](https://github.com/TillMacher/apscale_gui)
            - [TaxonTableTools2](https://github.com/TillMacher/TaxonTableTools2)
            - [VSEARCH](https://github.com/torognes/vsearch)
            - [CUTADAPT](https://github.com/marcelm/cutadapt)
            - [SWARM](https://github.com/torognes/swarm)
            """)
        # Tutorials
        with st.expander("🎥 Video Tutorials", expanded=False):
            st.markdown("""
            - coming soon
            """)
        # Manual
        with st.expander("📖 Documentation", expanded=False):
            st.markdown("""
            - coming soon
            """)
    with col2:
        # Citations
        with st.expander("📑 Citations", expanded=False):
            st.markdown("""

            APSCALE-Nanopore
            - coming soon

            CUTADAPT
            - Martin, M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet. Journal, 17(1), Article 1.

            VSEARCH
            - Rognes, T., Flouri, T., Nichols, B., Quince, C., & Mahé, F. (2016). VSEARCH: a versatile open source tool for metagenomics. PeerJ, 4, e2584.

            SWARM
            - Mahé, F., Czech, L., Stamatakis, A., Quince, C., de Vargas, C., Dunthorn, M., & Rognes, T. (2021). Swarm v3: Towards tera-scale amplicon clustering. Bioinformatics, 38(1), 267–269. https://doi.org/10.1093/bioinformatics/btab493

            """)
        with st.expander("📦 Package versions", expanded=False):
            get_package_versions()

########################################################################################################################
# APSCALE-Nanopore (raw data processing)
def page_apscale_nanopore():
    st.title('🧬 APSCALE-Nanopore')
    refresh_button()
    st.markdown(
        "Adjust the settings of your project and run the raw data processing. Raw files are expected in `1_raw_data/data`. "
        "The settings are stored in the project's settings file and are **saved when you start the analysis**.")
    if not project_selected():
        return

    check_dependencies()

    # Databases
    available_databases = {Path(i).name: Path(i) for i in glob.glob(str(database_folder / '*')) if Path(i).is_dir()}
    database_expander(available_databases)

    raw_data = glob.glob(str(project_folder / '1_raw_data' / 'data' / '*.fastq*'))
    n_raw_data = len(raw_data)
    if n_raw_data == 0:
        st.error(f'No raw data files were found! Please copy your .fastq files to "{project_folder}/1_raw_data/data"')
        return

    st.success(f'Found {n_raw_data} raw data files!')

    settings_xlsx = project_folder / Path(str(project_name) + '_settings.xlsx')
    if not settings_xlsx.exists():
        st.warning(f'⚠️ Could not find the settings file: "{settings_xlsx}"')
        return

    # Read Settings file
    settings_df = pd.read_excel(settings_xlsx, sheet_name='Settings').fillna('')
    demultiplexing_df = pd.read_excel(settings_xlsx, sheet_name='Demultiplexing').fillna('')

    # Streamlit forgets the widget values when you switch pages: then simply read the settings file again
    if st.session_state.get("_last_settings_xlsx") != settings_xlsx or 'minimum quality' not in st.session_state:
        st.session_state["_last_settings_xlsx"] = settings_xlsx
        read_settings_file(settings_xlsx, settings_df, demultiplexing_df)

    ############################################################################################################
    st.write('#### 1) Settings')
    col_left, col_right = st.columns(2)
    with col_left:
        with st.expander("⚙️ General settings", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                # Values are text, because the settings file is read as text (otherwise e.g. "8" is not found)
                cpu_values = ['auto'] + [str(i) for i in range(1, multiprocessing.cpu_count()+1)][::-1]
                if st.session_state.get('cpu count') not in cpu_values:
                    st.session_state['cpu count'] = 'auto'
                st.selectbox(label='CPU count', key='cpu count', options=cpu_values)
            with col2:
                st.selectbox(label='APSCALE-Nanopore mode', key='nanopore mode', options=['linear', 'live base-calling'])

        with st.expander("🧬 Index Demultiplexing", expanded=True):
            st.selectbox(label='Skip demultiplexing', key='sd', options=[False, True])
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='Number of allowed errors', key='allowed errors index')
            with col2:
                st.info('Please adjust the Demultiplexing sheet according to your dataset! (Only the first 10 rows are shown)')
            if st.session_state['sd'] == False:
                st.dataframe(demultiplexing_df[['ID', 'Forward index 5-3', 'Reverse index 5-3']].head(10))
                if st.button('📄 Open demultiplexing sheet', width='stretch'):
                    open_file(settings_xlsx)

        with st.expander("✂️ Primer Trimming", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='Number of allowed errors', key='allowed errors primer')
            with col2:
                st.info('Please adjust the Demultiplexing sheet according to your dataset! (Only the first 10 rows are shown)')
            st.dataframe(demultiplexing_df[['ID', 'Forward primer 5-3', 'Reverse primer 5-3', 'Minimum length','Maximum length']].head(10))
            if st.session_state['sd'] == True:
                col3, col4 = st.columns(2)
                with col3:
                    st.info(f'Found {n_raw_data} raw files.')
                with col4:
                    if st.button('Import raw data and update "Demultiplexing" sheet', width='stretch'):
                        import_raw_data(project_folder, settings_xlsx, demultiplexing_df)
                        st.rerun() # show the updated sheet
            if st.button('📄 Open demultiplexing sheet ', width='stretch'):
                open_file(settings_xlsx)

    with col_right:
        with st.expander("📉 Quality Filtering", expanded=True):
            st.text_input(label='Minimum average PHRED quality', key='minimum quality')

        with st.expander("🌀 Clustering and Denoising", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Clustering/denoising mode', key='mode', options=['ESVs', 'Swarms', 'denoised OTUs', 'Swarm OTUs'])
            with col2:
                st.selectbox(label='Representative sequence', key='representative', options=['centroid', 'consensus'])
            col1, col2, col3 = st.columns(3)
            with col1:
                st.text_input(label='Alpha value', key='alpha')
            with col2:
                st.text_input(label='Percentage identity', key='percid')
            with col3:
                st.text_input(label='SWARM d value', key='d')
            if st.session_state['mode'] == 'ESVs':
                st.info(f'Using alpha value: {st.session_state["alpha"]}')
            if st.session_state['mode'] == 'Swarms':
                st.info(f'Using SWARM d value: {st.session_state["d"]}')
                st.info('Swarm always uses the seed (= centroid) as representative sequence.')
            if st.session_state['mode'] == 'denoised OTUs':
                st.info(f'Using alpha value: {st.session_state["alpha"]}')
                st.info(f'Using percid value: {st.session_state["percid"]}')
            if st.session_state['mode'] == 'Swarm OTUs':
                st.info(f'Using SWARM d value: {st.session_state["d"]}')
                st.info(f'Using percid value: {st.session_state["percid"]}')

        with st.expander("📊 Read Table", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='Read cutoff', key='minimum reads')
            with col2:
                try:
                    cutoff = float(st.session_state['minimum reads'])
                except ValueError:
                    cutoff = None
                    st.error('Please enter a number!')
                if cutoff is not None and cutoff < 1:
                    st.info('Relative threshold detected.')
                    st.info(f'Example: For 60,000 reads → cutoff = {60000 * cutoff:.0f} reads')
                elif cutoff is not None:
                    st.info('Absolute threshold detected.')

        with st.expander("🎯 Taxonomic Assignment", expanded=True):
            st.selectbox(label='Perform taxonomic assignment', key='apscale blast', options=['Yes', 'No'])
            st.selectbox(label='Task', key='task', options=['megablast', 'blastn', 'dc-megablast'])
            # Pre-select the database of the settings file
            database_names = sorted(available_databases.keys())
            last_db = Path(str(st.session_state.get('apscale db', ''))).name
            if 'selected_db' not in st.session_state and last_db in database_names:
                st.session_state['selected_db'] = last_db
            selected_db = st.selectbox(label='Database', key='selected_db', options=database_names)
            st.caption('Standard settings of APSCALE-blast (database thresholds, if available). '
                       'For all options (thresholds, filter, re-BLAST, GBIF validation) use the page "🎯 APSCALE-BLAST".')

    if st.button('📄 Open settings file', width='stretch'):
        open_file(settings_xlsx)

    ############################################################################################################
    st.write('#### 2) Run APSCALE-Nanopore')
    with st.container(border=True):
        if st.session_state['nanopore mode'] == 'live base-calling':
            st.warning('Live base-calling is currently only possible through the command line.')
            return
        if selected_db == None and st.session_state['apscale blast'] == 'Yes':
            st.warning('Please select a database! (see "🗄️ APSCALE databases" above)')
            return
        if selected_db != None and ' ' in str(available_databases[selected_db]) and st.session_state['apscale blast'] == 'Yes':
            st.error(
                "Invalid database path: it contains spaces.\n"
                "blastn cannot handle paths with whitespace.\n"
                "Please choose a path without spaces and try again.")
            return

        col1, col2 = st.columns(2)
        with col1:
            st.text('Select tasks to perform:')
            all_steps = {"1": "Index demultiplexing", "2": "Primer trimming",
                         "3": "Quality filtering", "4": "Clustering/denoising", "5": "Read table",
                         "6": "Tax. assignment"}
            selected_steps = {}
            for key, label in all_steps.items():
                selected_steps[key] = st.toggle(label, key=f"step_{key}", value=True)

            # Example: get list of selected steps
            active_steps = [all_steps[k] for k, v in selected_steps.items() if v]

        with col2:
            if st.session_state['sd'] == True:
                st.warning(
                    '⚠️ Demultiplexing is disabled. Raw FASTQ files will be copied directly '
                    'to the folder **2_index_demultiplexing** without processing.'
                )
            st.info(
                "✅ All required information is available. "
                "Before starting raw data processing, please review the **Demultiplexing** sheet."
            )

        if st.button('▶️ Run APSCALE-Nanopore', type='primary', width='stretch'):
            if st.session_state['apscale blast'] == 'Yes':
                st.session_state['apscale db'] = available_databases[selected_db]
            update_settings_file(settings_xlsx, settings_df, demultiplexing_df)
            # APSCALE-Nanopore runs in a separate Python process (in the background), its output is shown here and in the terminal
            code = ("from pathlib import Path\n"
                    "import pandas as pd\n"
                    "from apscale_nanopore.__main__ import apscale_nanopore\n"
                    f"settings_xlsx = Path({str(settings_xlsx)!r})\n"
                    "settings_df = pd.read_excel(settings_xlsx, sheet_name='Settings')\n"
                    "demultiplexing_df = pd.read_excel(settings_xlsx, sheet_name='Demultiplexing')\n"
                    f"apscale_nanopore(Path({str(project_folder)!r}), settings_df, demultiplexing_df, {active_steps!r}, {bool(st.session_state['sd'])!r})\n"
                    "print('Finished APSCALE-Nanopore!')\n")
            run_with_output('APSCALE-Nanopore', [sys.executable, '-c', code])

########################################################################################################################
# APSCALE-blast (same as in APSCALE-GUI)
def run_apscale_blast(project_folder, available_fasta_files, available_databases):
    # APSCALE-blast is run with its command line interface, so the GUI uses exactly the same options
    # (thresholds, filter modes, re-BLAST, report) as "apscale_blast -h"
    database = available_databases[st.session_state['database']]
    query_fasta = available_fasta_files[st.session_state['query_fasta']]
    output_folder = project_folder / '7_taxonomic_assignment' / f'blastn_{query_fasta.name.replace(".fasta", "")}'

    if ' ' in str(database):
        st.error(
            "Invalid database path: it contains spaces.\n"
            "blastn cannot handle paths with whitespace.\n"
            "Please choose a path without spaces and try again.")
        return

    cmd = [sys.executable, '-m', 'apscale_blast',
           '-db', str(database),
           '-q', str(query_fasta),
           '-o', str(output_folder),
           '-n_cores', str(st.session_state['n_cores']),
           '-task', st.session_state['task'],
           '-subset_size', str(st.session_state['subset_size']),
           '-max_target_seqs', str(st.session_state['max_target_seqs']),
           '-filter', st.session_state['filter_mode'],
           '-rating_range', str(st.session_state['rating_range']),
           '-sim_range', str(st.session_state['sim_range']),
           '-min_coverage', str(st.session_state['min_coverage'])]

    # Masking is enabled by default, "-masking" disables it
    if st.session_state['masking'] == False:
        cmd += ['-masking']

    # Thresholds: own values, or the thresholds of db_thresholds.xlsx (all taxa or taxon-specific)
    if st.session_state['blast_thresholds_choice'] == 'Custom thresholds':
        cmd += ['-thresholds', st.session_state['custom_thresholds']]
    else:
        cmd += ['-threshold_level', st.session_state['threshold_level']]

    # Re-BLAST of low-similarity sequences against a second database
    if st.session_state['use_reblast'] == True and st.session_state.get('reblast_database') in available_databases:
        cmd += ['-db2', str(available_databases[st.session_state['reblast_database']]),
                '-reblast_sim', str(st.session_state['reblast_sim'])]

    print(' '.join(cmd))
    if run_with_output('APSCALE-blast', cmd):
        st.success(f'Results: "{output_folder}"')
        # Taxon table for TaxonTableTools2 in 9_results (named after the results folder, e.g. "blastn_My_project_reads_TTT.xlsx")
        taxonomy_table_file = output_folder / f'{output_folder.name}_taxonomy.xlsx'
        taxon_table = create_taxon_table(project_folder, taxonomy_table_file, output_folder.name)
        if taxon_table:
            st.success(f'Taxon table for TaxonTableTools2: "9_results/{taxon_table.name}"')

########################################################################################################################
# Database Finder
# Only databases that can be built with the APSCALE-blast Database Creator (apscale_blast dbcreator) are recommended.
# "keywords" are used to find a matching database in the APSCALE_databases folder (folder name contains all keywords).

vertebrate_databases = {
    '12S rRNA': [
        {'database': 'MIDORI2 – srRNA (12S)', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._srRNA_BLAST.fasta', 'keywords': ['midori2', 'srrna'], 'recommended': True,
         'note': 'Curated mitochondrial reference database, best coverage for vertebrate 12S.'},
        {'database': 'BOLD – 12S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a 12S database)', 'keywords': ['bold', '12s'], 'recommended': False,
         'note': 'Alternative with fewer 12S sequences.'},
    ],
    '16S rRNA': [
        {'database': 'MIDORI2 – lrRNA (16S)', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._lrRNA_BLAST.fasta', 'keywords': ['midori2', 'lrrna'], 'recommended': True,
         'note': 'Curated mitochondrial reference database for 16S.'},
        {'database': 'BOLD – 16S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a 16S database)', 'keywords': ['bold', '16s'], 'recommended': False,
         'note': 'Alternative with fewer 16S sequences.'},
    ],
    'COI': [
        {'database': 'BOLD – COI', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a COI database)', 'keywords': ['bold', 'coi'], 'recommended': True,
         'note': 'The main DNA barcode reference library for COI.'},
        {'database': 'MIDORI2 – CO1', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._CO1_BLAST.fasta', 'keywords': ['midori2', 'co1'], 'recommended': False,
         'note': 'Alternative based on GenBank sequences.'},
    ],
    'Cytb': [
        {'database': 'MIDORI2 – Cytb', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._Cytb_BLAST.fasta', 'keywords': ['midori2', 'cytb'], 'recommended': True,
         'note': 'Curated mitochondrial reference database for Cytb.'},
        {'database': 'BOLD – CYTB', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a CYTB database)', 'keywords': ['bold', 'cytb'], 'recommended': False,
         'note': 'Alternative with fewer Cytb sequences.'},
    ],
}

invertebrate_databases = {
    'COI': vertebrate_databases['COI'],
    '16S rRNA': vertebrate_databases['16S rRNA'],
    '12S rRNA': [vertebrate_databases['12S rRNA'][0]],
    '18S rRNA': [
        {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
         'note': 'Comprehensive SSU rRNA database (18S of all eukaryotes).'},
        {'database': 'BOLD – 18S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an 18S database)', 'keywords': ['bold', '18s'], 'recommended': False,
         'note': 'Alternative with fewer 18S sequences.'},
    ],
}

silva_18s = {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
             'note': 'Comprehensive SSU rRNA database (18S of all eukaryotes).'}
pr2_18s = {'database': 'PR2', 'source': 'PR2', 'file': 'pr2_version_..._SSU_UTAX.fasta.gz', 'keywords': ['pr2'], 'recommended': True,
           'note': 'Curated 18S database for protists (incl. diatoms and other algae).'}

database_finder = {
    'Fish': vertebrate_databases,
    'Amphibians': vertebrate_databases,
    'Reptiles': vertebrate_databases,
    'Birds': vertebrate_databases,
    'Mammals': vertebrate_databases,
    'Invertebrates (e.g. insects, macroinvertebrates)': invertebrate_databases,
    'Plants': {
        'rbcL': [
            {'database': 'BOLD – rbcL', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a rbcL database)', 'keywords': ['bold', 'rbcl'], 'recommended': True,
             'note': 'Plant DNA barcode reference library for rbcL.'},
        ],
        'matK': [
            {'database': 'BOLD – matK', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a matK database)', 'keywords': ['bold', 'matk'], 'recommended': True,
             'note': 'Plant DNA barcode reference library for matK.'},
        ],
        'trnL': [
            {'database': 'trnL', 'source': 'trnL', 'file': 'trnL.fasta.gz', 'keywords': ['trnl'], 'recommended': True,
             'note': 'Chloroplast trnL reference database (CRUX / Anacapa).'},
        ],
        'ITS2': [
            {'database': 'ITS2 (vascular plants)', 'source': 'ITS2', 'file': 'ITS2.fasta.gz', 'keywords': ['its2'], 'recommended': True,
             'note': 'Global ITS2 reference database for vascular plants.'},
            {'database': 'BOLD – ITS', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an ITS database)', 'keywords': ['bold', 'its'], 'recommended': False,
             'note': 'Alternative (ITS, ITS1 and ITS2 sequences of all groups).'},
        ],
    },
    'Fungi': {
        'ITS (ITS1/ITS2)': [
            {'database': 'UNITE', 'source': 'UNITE', 'file': 'UNITE_sh_general_release_..._all_eukaryotes_....fasta.gz', 'keywords': ['unite'], 'recommended': True,
             'note': 'The reference database for fungal ITS.'},
            {'database': 'BOLD – ITS', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an ITS database)', 'keywords': ['bold', 'its'], 'recommended': False,
             'note': 'Alternative with fewer fungal ITS sequences.'},
        ],
        '18S rRNA': [silva_18s, dict(pr2_18s, recommended=False)],
    },
    'Diatoms': {
        'rbcL': [
            {'database': 'Diat.barcode', 'source': 'DiatBarcode', 'file': '..._Diat.barcode_release-version_....xlsx', 'keywords': ['diat'], 'recommended': True,
             'note': 'Curated rbcL reference database for diatoms (freshwater biomonitoring).'},
        ],
        '18S rRNA': [pr2_18s, dict(silva_18s, recommended=False)],
    },
    'Protists': {
        '18S rRNA': [pr2_18s, dict(silva_18s, recommended=False)],
    },
    'Bacteria & Archaea': {
        '16S rRNA': [
            {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
             'note': 'Comprehensive SSU rRNA database (16S of bacteria and archaea).'},
        ],
    },
    'All eukaryotes (universal 18S)': {
        '18S rRNA': [silva_18s, dict(pr2_18s, recommended=False)],
    },
}

def find_local_databases(keywords):
    # Folders in APSCALE_databases whose name contains all keywords
    if not database_folder.exists():
        return []
    return [f.name for f in database_folder.iterdir() if f.is_dir() and all(k in f.name.lower() for k in keywords)]

def page_database_finder():
    st.title('🧭 Database Finder')
    refresh_button()
    st.markdown(
        "Find a suitable reference database for your **taxonomic group** and **marker**. "
        "Only databases that can be built with the **APSCALE-blast Database Creator** are recommended.")

    other = 'Other'
    col1, col2 = st.columns(2)
    with col1:
        group = st.selectbox('Taxonomic group:', list(database_finder.keys()) + [other], key='finder_group')
    with col2:
        markers = list(database_finder[group].keys()) if group != other else []
        marker = st.selectbox('Marker:', markers + [other], key='finder_marker')

    if group == other or marker == other:
        st.warning(
            'No database from the Database Creator fits this combination. '
            'Please build a **custom database** in the Database Creator ("🧬 Custom APSCALE database") '
            'from your own sequences (.fasta or .xlsx with taxonomy).')
    else:
        st.write(f'#### Databases for {group} – {marker}')
        for entry in database_finder[group][marker]:
            with st.container(border=True):
                label = '✅ Recommended' if entry['recommended'] else '➖ Alternative'
                st.markdown(f"**{entry['database']}** · {label}")
                st.write(entry['note'])
                st.caption(f"Database Creator: \"{entry['source']}\" · input file: {entry['file']}")
                local_databases = find_local_databases(entry['keywords'])
                if local_databases:
                    st.success('Already in your APSCALE_databases folder: ' + ', '.join(local_databases))
                else:
                    st.info('Not found in your APSCALE_databases folder. Download it from the Database Hub (if available) or build it with the Database Creator.')

    st.divider()
    col1, col2 = st.columns(2)
    with col1:
        if st.button('🗃️ Open Database Creator', type='primary', width='stretch'):
            cmd = [sys.executable, '-m', 'apscale_blast', 'dbcreator']
            if sys.platform != "win32":
                subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, preexec_fn=os.setpgrp)
            else:
                subprocess.Popen(cmd, creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP)
            st.success("Database Creator started — it will open in a new browser tab.")
    with col2:
        if st.button('🌐 Open Database Hub', key='finder_hub', width='stretch'):
            webbrowser.open('https://seafile.rlp.net/d/c172d076de1e4c45b594/')

########################################################################################################################
# APSCALE-BLAST
def page_apscale_blast():
    st.title('🎯 APSCALE-BLAST')
    refresh_button()
    st.markdown(
        "Assign taxonomy to the sequences of your read table using **blastn** against a local APSCALE database. "
        "The results (taxonomy table, report and methods text) are written to `7_taxonomic_assignment/blastn_...`.")
    if not project_selected():
        return

    # Databases
    available_databases = {Path(i).name: Path(i) for i in glob.glob(str(database_folder / '*')) if Path(i).is_dir()}
    available_fasta_files = {Path(i).name:Path(i) for i in glob.glob(str(project_folder / '6_read_table' / 'data' / '*.fasta'))}

    database_expander(available_databases)

    if available_fasta_files == {}:
        st.info('No read table FASTA files found. Please build the read table first ("🧬 APSCALE-Nanopore").')
        return
    if available_databases == {}:
        st.info('No APSCALE databases found. Please download a database first (see above).')
        return

    st.write('#### 1) Settings')
    col_left, col_right = st.columns(2)
    with col_left:
        # Database & query
        with st.expander("🗄️ Database & Query", expanded=True):
            st.selectbox(label='Database', key='database', options=sorted(available_databases.keys()))
            st.selectbox(label='Query FASTA', key='query_fasta', options=sorted(available_fasta_files.keys()))

        # Thresholds of the selected database
        selected_database = available_databases[st.session_state['database']]
        thresholds_xlsx = selected_database / 'db_thresholds.xlsx'
        with st.expander("⚖️ Thresholds", expanded=True):
            # Options: thresholds of db_thresholds.xlsx (all taxa + each available taxonomic level), or own values
            threshold_options = {}
            if thresholds_xlsx.exists():
                thresholds_df = pd.read_excel(thresholds_xlsx, sheet_name=0).fillna('')
                all_row = thresholds_df[thresholds_df['Taxon'] == 'All'].iloc[0]
                all_values = ', '.join([str(round(float(all_row[level]), 1)) for level in ['species', 'genus', 'family', 'order', 'class']])  # column names as in db_thresholds.xlsx
                threshold_options[f'Database thresholds – all taxa ({all_values}) – recommended'] = 'all'
                for level in ['phylum', 'class', 'order', 'family', 'genus']:
                    if level in thresholds_df['Level'].values:
                        threshold_options[f'Database thresholds – {level}-specific'] = level
            else:
                threshold_options['Default thresholds (98, 95, 90, 87, 85)'] = 'all'
            threshold_options['Custom thresholds'] = 'custom'

            # Default: the thresholds of the database (first option) - also every time another database is selected
            if st.session_state.get('blast_thresholds_database') != selected_database or st.session_state.get('blast_thresholds_choice') not in threshold_options:
                st.session_state['blast_thresholds_choice'] = list(threshold_options.keys())[0]
                st.session_state['blast_thresholds_database'] = selected_database
            st.selectbox('Similarity thresholds (species, genus, family, order, class):', list(threshold_options.keys()), key='blast_thresholds_choice',
                         help='The database thresholds are calculated for each database with the Database Optimiser (db_thresholds.xlsx). '
                              'With taxon-specific thresholds, each sequence gets the thresholds of its taxon (e.g. its class); '
                              'taxa based on less than 50 sequences use the thresholds of all taxa.')
            st.session_state['threshold_level'] = threshold_options[st.session_state['blast_thresholds_choice']]

            if st.session_state['blast_thresholds_choice'] == 'Custom thresholds':
                st.text_input('Thresholds (comma-separated):', value='98,95,90,87,85', key='custom_thresholds')
            elif st.session_state['threshold_level'] != 'all':
                # Show the taxon-specific thresholds of the selected level
                level = st.session_state['threshold_level']
                st.dataframe(thresholds_df[thresholds_df['Level'] == level], hide_index=True, height=200)

            if not thresholds_xlsx.exists():
                st.warning(f'No database-specific thresholds (db_thresholds.xlsx) found for "{selected_database.name}". '
                           'We recommend to calculate them once with the Database Optimiser (may take a while).')
                if st.button('📐 Calculate thresholds (Database Optimiser)', width='stretch'):
                    if run_with_output('Database Optimiser', [sys.executable, '-m', 'apscale_blast', 'dboptimiser', '-db', str(selected_database),
                                                              '-n_cores', str(max(1, multiprocessing.cpu_count() - 2))]):
                        st.rerun()

    with col_right:
        # Filter settings
        with st.expander("🔍 Filter", expanded=True):
            filter_mode_dict = {'1: similarity → e-value → rating (optional)': "1",
                                '2: e-value → similarity → rating (optional)': "2",
                                '3: similarity → rating (optional)': "3",
                                '4: query identity (similarity × coverage) → bit score → rating (optional)': "4"}
            filter_mode_key = st.selectbox(label='Filter mode', key='filter_mode_key', options=list(filter_mode_dict.keys()), index=1)
            st.session_state["filter_mode"] = filter_mode_dict[filter_mode_key]
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Masking', key='masking', options=[True, False], index=0)
                st.selectbox(label='Rating range', key='rating_range', options=[i for i in range(0, 11)], index=5)
            with col2:
                st.number_input(label='Minimum query coverage (%)', key='min_coverage', min_value=0, max_value=100, value=80,
                                help='Shorter local alignments are ignored, even if their similarity is higher.')
                st.selectbox(label='Similarity range', key='sim_range', options=[i for i in range(0, 11)], index=0)
        # General settings
        with st.expander("⚙️ General settings", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='n_cores', key='n_cores', value=max(1, multiprocessing.cpu_count()-2))  # at least 1 core
                st.text_input(label='subset_size', key='subset_size', value=100)
            with col2:
                st.selectbox(label='Task', key='task', options=['blastn', 'megablast', 'dc-megablast'], index=1)
                st.text_input(label='max_target_seqs', key='max_target_seqs', value=20)
        # Re-BLAST
        with st.expander("🔁 Re-BLAST (optional)", expanded=False):
            st.toggle('Re-BLAST low-similarity sequences against a second database', key='use_reblast',
                      help='Sequences below the similarity, without a species-level assignment, or ambiguous within a genus (F2/F3) '
                           'are BLASTed again against the second database.')
            other_databases = [i for i in sorted(available_databases.keys()) if i != st.session_state['database']]
            if st.session_state['use_reblast'] == True:
                if other_databases == []:
                    st.warning('Please download a second database first.')
                else:
                    st.selectbox('Second database', key='reblast_database', options=other_databases)
                    st.number_input('Re-BLAST sequences below this similarity (%)', key='reblast_sim', min_value=0.0, max_value=100.0, value=99.0)

    # Run blast
    st.write('#### 2) Run APSCALE-BLAST')
    if st.session_state['blast_thresholds_choice'] == 'Custom thresholds' and len(st.session_state['custom_thresholds'].split(',')) != 5:
        st.error('Please enter 5 comma-separated thresholds (species, genus, family, order, class).')
    elif st.button(f'🎯 Start taxonomic assignment', type='primary', width='stretch'):
        run_apscale_blast(project_folder, available_fasta_files, available_databases)

    ############################################################################################################
    st.write('#### 3) GBIF validation (optional)')
    st.markdown('Validate the species assignments with GBIF occurrences in your study area (flags F5–F7), or only replace synonyms by their accepted names.')
    taxonomy_tables = {}
    for blast_folder in sorted(glob.glob(str(project_folder / '7_taxonomic_assignment' / '*'))):
        for file in sorted(Path(blast_folder).glob('*.xlsx')):
            if ('_taxonomy' in file.name or file.name.endswith('_reblast.xlsx')) and '_gbif' not in file.name and not file.name.startswith('~$'):
                taxonomy_tables[f'{Path(blast_folder).name}/{file.name}'] = file

    if taxonomy_tables == {}:
        st.info('No APSCALE-blast taxonomy tables found yet. Please run APSCALE-BLAST first.')
        return

    with st.container(border=True):
        col1, col2 = st.columns(2)
        with col1:
            st.selectbox('Taxonomy table', key='gbif_table', options=list(taxonomy_tables.keys()))
            gbif_mode = st.selectbox('Mode', key='gbif_mode', options=['Occurrence validation', 'Synonyms only'])
        with col2:
            if gbif_mode == 'Occurrence validation':
                area = st.selectbox('Search area', key='gbif_area', options=['Countries', 'Continent', 'Latitude, longitude, radius'])
                if area == 'Countries':
                    st.text_input('Countries (comma-separated ISO codes)', key='gbif_countries', value='DE,LU,FR')
                elif area == 'Continent':
                    st.selectbox('Continent', key='gbif_continent', options=['europe', 'africa', 'asia', 'north_america', 'south_america', 'oceania', 'antarctica'])
                else:
                    st.text_input('Latitude, longitude, radius (km)', key='gbif_latlonrad', value='50.1,6.2,100')
        if gbif_mode == 'Occurrence validation':
            col1, col2, col3, col4 = st.columns(4)
            with col1:
                st.number_input('Minimum similarity (%)', key='gbif_similarity', min_value=0.0, max_value=100.0, value=98.0)
            with col2:
                st.checkbox('Habitat', key='gbif_habitat', help='Fetch the habitat of each species from GBIF.')
            with col3:
                st.checkbox('Flag 7', key='gbif_f7', help='Species occurrences of the same genus.')
            with col4:
                st.checkbox('Suggestions only', key='gbif_suggest', help='Do not replace species: GBIF-based changes are only reported in the '
                                                                          '"GBIF suggestion" column (recommended for poorly documented regions).')

        if st.button('🌿 Start GBIF validation', width='stretch'):
            cmd = [sys.executable, '-m', 'apscale_blast', 'gbif', '-q', str(taxonomy_tables[st.session_state['gbif_table']])]
            if gbif_mode == 'Synonyms only':
                cmd += ['-synonyms']
            else:
                if area == 'Countries':
                    cmd += ['-countries', st.session_state['gbif_countries'].replace(' ', '')]
                elif area == 'Continent':
                    cmd += ['-continent', st.session_state['gbif_continent']]
                else:
                    cmd += ['-latlonrad', st.session_state['gbif_latlonrad'].replace(' ', '')]
                cmd += ['-similarity', str(st.session_state['gbif_similarity'])]
                if st.session_state['gbif_habitat']:
                    cmd += ['-habitat']
                if st.session_state['gbif_f7']:
                    cmd += ['-f7']
                if st.session_state['gbif_suggest']:
                    cmd += ['-suggest']
            print(' '.join(cmd))
            if run_with_output('GBIF validation', cmd):
                st.success('The results ("..._gbif.xlsx") are saved next to the taxonomy table.')

########################################################################################################################
# Quality Report
def page_quality_report():
    st.title('📈 Quality Report')
    refresh_button()
    st.markdown(
        "Create quality reports (PHRED scores and read lengths) for your raw, demultiplexed or primer-trimmed data. "
        "The reports are written to `8_nanopore_report/data`.")
    if not project_selected():
        return

    st.write('#### 1) Generate report')
    with st.container(border=True):
        st.selectbox(label='Select folder', key='qc_folder', options=["1_raw_data", "2_index_demultiplexing", "3_primer_trimming"])
        if st.button(f'📈 Generate report for "{st.session_state["qc_folder"]}"', type='primary', width='stretch'):
            code = ("from pathlib import Path\n"
                    "from apscale_nanopore.__main__ import quality_report\n"
                    f"quality_report(Path({str(project_folder)!r}), {st.session_state['qc_folder']!r})\n"
                    "print('Finished creating the report!')\n")
            run_with_output('Quality report', [sys.executable, '-c', code])

    st.write('#### 2) Display report')
    output_folder = project_folder / '8_nanopore_report' / 'data'
    available_reports = {Path(i).name: Path(i) for i in glob.glob(str(output_folder / '*')) if Path(i).is_dir()}
    if not available_reports:
        st.info('No quality reports found. Please generate a report first.')
        return

    plots = {
        'Mean PHRED distribution': 'mean_phred_distribution',
        'Quality by length-bin': 'quality_by_lengthbin',
        'Quality vs. length': 'quality_vs_length',
        'Read length distribution': 'read_length_distribution'
    }
    col1, col2 = st.columns(2)
    with col1:
        st.selectbox(label='Available reports', key='report_to_display', options=available_reports.keys())
    with col2:
        st.selectbox(label='Select plot to display', key='report_display', options=[None] + list(plots.keys()))

    files = glob.glob(str(available_reports[st.session_state['report_to_display']] / '*.html'))
    if files and st.session_state['report_display'] != None:
        selected_files = [i for i in files if plots[st.session_state['report_display']] in i]
        if selected_files:
            with open(selected_files[0], "r", encoding="utf-8") as f:
                html_content = f.read()
            show_html(html_content, height=550)
        else:
            st.info('This plot is not available for the selected report.')

########################################################################################################################
# Summary Report
def page_summary_report():
    st.title('📋 Summary Report')
    refresh_button()
    st.markdown('The summary report is automatically created and updated when running APSCALE-Nanopore.')
    if not project_selected():
        return

    output_folder = project_folder / '8_nanopore_report' / 'main'
    available_reports = {Path(i).name: Path(i) for i in glob.glob(str(output_folder / '*.html'))}
    if not available_reports:
        st.info('No summary report found. Please run APSCALE-Nanopore first ("🧬 APSCALE-Nanopore").')
        return

    for file in available_reports.values():
        if file.exists():
            with open(file, "r", encoding="utf-8") as f:
                html_content = f.read()
            show_html(html_content, height=800)

########################################################################################################################
# Simulation
def page_simulation():
    st.title('🧪 Simulation')
    refresh_button()
    st.markdown(
        "Simulate Nanopore datasets of different qualities with **Badread**, to test the accuracy of APSCALE-Nanopore. "
        "All qualities are written into the **active project** and processed in one go: each sample exists once per quality "
        "(e.g. `Sample_1_good`) with its own tags. The true composition is saved in the project folder `ground_truth`.")
    if not project_selected():
        return
    if shutil.which('badread') is None:
        st.error('Badread is not installed. Install it with: `conda install -c conda-forge -c bioconda badread` '
                 '(see https://github.com/rrwick/Badread), then restart APSCALE-Nanopore.')

    ############################################################################################################
    st.write('#### 1) Sequences and samples')
    col_left, col_right = st.columns(2)
    with col_left:
        with st.container(border=True):
            fasta_upload = st.file_uploader('FASTA file with the barcode sequences', type=['fasta', 'fa', 'fas', 'txt'], key='sim_fasta',
                                            help='The region between the primers (without primers and tags). Headers as exported by '
                                                 'TaxonTableTools2: ">HASH;Lowest_taxon", ">HASH;Phylum;...;Species", or only the species name.')
            st.text_input("Forward primer (5'-3')", key='sim_fwd')
            st.text_input("Reverse primer (5'-3')", key='sim_rev')
            st.multiselect('Qualities', key='sim_qualities', options=list(simulate_datasets.qualities),
                           default=list(simulate_datasets.qualities),
                           help='very good: ~Q30 | good: ~Q20 (R10.4.1) | moderate: ~95% identity | '
                                'bad: ~90% (R9.4.1) | very bad: ~80%. The same community is used for all qualities.')
    with col_right:
        with st.container(border=True):
            col1, col2 = st.columns(2)
            with col1:
                st.number_input('Number of samples (per quality)', key='sim_n_samples', min_value=1, max_value=384, value=10)
            with col2:
                st.number_input('Sequencing depth (reads per sample)', key='sim_reads', min_value=100, max_value=1000000, value=10000, step=1000)
            distribution = st.radio('Distribution of the sequences', key='sim_distribution',
                                    options=['Random', 'Unique samples'],
                                    captions=['Each sequence is in a part of the samples, with uneven read numbers.',
                                              'Each sequence is in exactly one sample: every detection in another sample is a tag jump.'])
            if distribution == 'Random':
                st.slider('Chance that a sequence is in a sample', key='sim_presence', min_value=0.05, max_value=1.0, value=0.5, step=0.05)

    if st.button('🧬 Create samples and community', width='stretch'):
        if fasta_upload is None:
            st.error('Please upload a FASTA file.')
        elif st.session_state['sim_fwd'] == '' or st.session_state['sim_rev'] == '':
            st.error('Please enter the forward and reverse primer.')
        else:
            try:
                sequences = simulate_datasets.read_fasta(io.StringIO(fasta_upload.getvalue().decode('utf-8')))
                samples_df, community_df = simulate_datasets.make_template(
                    sequences, int(st.session_state['sim_n_samples']),
                    st.session_state['sim_fwd'].strip(), st.session_state['sim_rev'].strip(),
                    int(st.session_state['sim_reads']), distribution == 'Unique samples',
                    st.session_state.get('sim_presence', 0.5), 1, st.session_state['sim_qualities'])
                st.session_state['sim_sequences'] = sequences
                st.session_state['sim_samples_df'] = samples_df
                st.session_state['sim_community_df'] = community_df
                # show the new tables in the editors
                st.session_state.pop('sim_samples_editor', None)
                st.session_state.pop('sim_community_editor', None)
            except ValueError as error:
                st.error(str(error))

    if 'sim_community_df' not in st.session_state:
        st.info('Upload a FASTA file, enter the primers and click "Create samples and community".')
        return

    ############################################################################################################
    st.write('#### 2) Samples and community')
    sequences = st.session_state['sim_sequences']
    st.markdown("**Community:** the number of reads of each sequence in each sample (0 = absent). "
                f"{len(sequences)} sequences ({st.session_state['sim_community_df']['Taxon'].nunique()} taxa). "
                "The same community is used for all qualities. **You can edit the table.**")
    community_df = st.data_editor(st.session_state['sim_community_df'], key='sim_community_editor', hide_index=True,
                                  disabled=['Hash', 'Taxon'], height=350)
    st.markdown("**Samples:** one row per sample and quality, each with its own tags. **You can edit the tags and primers.**")
    samples_df = st.data_editor(st.session_state['sim_samples_df'], key='sim_samples_editor', hide_index=True,
                                disabled=['Quality', 'Sample', 'ID'], height=350)

    ############################################################################################################
    st.write('#### 3) Simulate into the active project')
    with st.container(border=True):
        col1, col2 = st.columns(2)
        with col1:
            st.number_input('Tag jumps (% of the reads)', key='sim_tag_jumps', min_value=0.0, max_value=50.0, value=0.0, step=0.1,
                            help='Reads that get the tags of another sample of the same quality (e.g. by tag switching during library preparation).')
        with col2:
            st.number_input('Threads', key='sim_threads', min_value=1, max_value=multiprocessing.cpu_count(), value=max(1, multiprocessing.cpu_count() - 2))

        raw_files = simulate_datasets.simulation_files(project_folder, samples_df)
        existing = [f.name for f in raw_files.values() if f.exists()]
        other_raw_data = [Path(i).name for i in glob.glob(str(project_folder / '1_raw_data' / 'data' / '*.fastq*'))
                          if Path(i) not in raw_files.values()]
        st.markdown(f'Project: **{project_folder.name}** · new raw data files: ' + ', '.join(f'`{f.name}`' for f in raw_files.values()))
        if existing:
            st.warning('This project already contains a simulation (' + ', '.join(existing) + '). Please select or create a new project.')
        else:
            st.caption('The sheet "Demultiplexing" of the settings file will be replaced by the simulated samples.')
            if other_raw_data:
                st.warning(f'The project already contains {len(other_raw_data)} other raw data file(s) (e.g. {other_raw_data[0]}). '
                           'They are processed as well, but their samples are no longer in the Demultiplexing sheet. We recommend a new project.')

        start = st.button('▶️ Start simulation', type='primary', width='stretch',
                          disabled=existing != [] or shutil.which('badread') is None)
    if start:
        try:
            simulate_datasets.check_input(samples_df, community_df, sequences) # e.g. invalid tags: shown here at once
        except ValueError as error:
            st.error(str(error))
            return
        # The simulation runs in a separate Python process (command line version), its output is shown here and in the terminal
        temp_folder = Path(tempfile.mkdtemp())
        with open(temp_folder / 'sequences.fasta', 'w') as f:
            for hash_id, (taxon, seq) in sequences.items():
                f.write(f'>{hash_id};{taxon.replace(" ", "_")}\n{seq}\n')
        with pd.ExcelWriter(temp_folder / 'samples.xlsx', engine='openpyxl') as writer:
            samples_df.to_excel(writer, sheet_name='Samples', index=False)
            community_df.to_excel(writer, sheet_name='Community', index=False)
        cmd = [sys.executable, '-m', 'apscale_nanopore.simulate_datasets', 'simulate',
               '-fasta', temp_folder / 'sequences.fasta', '-samples', temp_folder / 'samples.xlsx', '-p', project_folder,
               '-tag_jumps', st.session_state['sim_tag_jumps'], '-threads', st.session_state['sim_threads']]
        if run_with_output('Simulation', cmd):
            st.success(f'Simulated the raw data files into "{project_folder.name}". Start the processing on the page "🧬 APSCALE-Nanopore".')
        shutil.rmtree(temp_folder, ignore_errors=True)

########################################################################################################################
# Data Analysis
def page_data_analysis():
    st.title('📊 Data Analysis')
    refresh_button()
    st.markdown("Continue with the analysis of your processed data.")
    if not project_selected():
        return

    with st.container(border=True):
        st.write('#### 🐙 TaxonTableTools2')
        st.write(
            "TaxonTableTools2 (TTT) is an easy-to-use graphical software designed for the analysis "
            "and visualization of DNA metabarcoding data. It enables biologists and researchers "
            "without bioinformatics experience to explore taxonomic datasets quickly, reproducibly, "
            "and interactively through a modern graphical user interface."
            )
        # The taxon tables (read table and taxonomy merged) are created at the end of each run in 9_results
        taxon_tables = sorted(glob.glob(str(project_folder / '9_results' / '*_TTT.xlsx')))
        if taxon_tables:
            st.markdown("Ready-to-use taxon tables for TTT (load them in TTT as Taxon Table, e.g. copy them to the folder "
                        "`TaXon_tables` of your TTT project):")
            st.markdown('\n'.join([f'- `{Path(i).relative_to(project_folder)}`' for i in taxon_tables]))
            if st.button('📂 Open results folder', width='stretch'):
                open_folder(project_folder / '9_results')
        else:
            st.info('No taxon table yet: it is created in "9_results" at the end of a run with taxonomic assignment.')
        if st.button('Learn More', width='stretch'):
            webbrowser.open("https://github.com/TillMacher/TaxonTableTools2")

########################################################################################################################
# Navigation

pages = {
    'Start': [
        st.Page(page_home, title='Home', icon='🏠', url_path='home', default=True),
    ],
    'Raw Data Processing': [
        st.Page(page_apscale_nanopore, title='APSCALE-Nanopore', icon='🧬', url_path='apscale_nanopore'),
    ],
    'Taxonomic Assignment': [
        st.Page(page_database_finder, title='Database Finder', icon='🧭', url_path='database_finder'),
        st.Page(page_apscale_blast, title='APSCALE-BLAST', icon='🎯', url_path='apscale_blast'),
    ],
    'Reports': [
        st.Page(page_quality_report, title='Quality Report', icon='📈', url_path='quality_report'),
        st.Page(page_summary_report, title='Summary Report', icon='📋', url_path='summary_report'),
    ],
    'Downstream': [
        st.Page(page_data_analysis, title='Data Analysis', icon='📊', url_path='data_analysis'),
    ],
    'Simulation': [
        st.Page(page_simulation, title='Simulation', icon='🧪', url_path='simulation'),
    ],
}

pg = st.navigation(pages, position='sidebar', expanded=True)
pg.run()
