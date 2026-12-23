import os
import sys
import subprocess
import stat

# Creates a shortcut that starts APSCALE-Nanopore with a double-click (no terminal needed):
#   Windows: "Start APSCALE-Nanopore.bat" + shortcuts with the APSCALE-Nanopore icon on the Desktop and in the Start menu
#   macOS:   "APSCALE-Nanopore.app" on the Desktop and in the Applications folder of the user
#   Linux:   "APSCALE-Nanopore.desktop" on the Desktop and in the app menu
# The shortcut starts APSCALE-Nanopore in the same Python (conda) environment in which this command was run.
# Usage: apscale_nanopore --shortcut

icon_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons')

def conda_paths():
    # Conda: the environment (e.g. .../envs/apscale4) and the conda installation (e.g. .../miniconda3); None if APSCALE-Nanopore is not installed with conda
    env = sys.prefix
    if not os.path.isdir(os.path.join(env, 'conda-meta')):
        return None, None
    root = os.path.dirname(os.path.dirname(env)) if os.path.basename(os.path.dirname(env)) == 'envs' else env
    return env, root

def desktop_folder():
    # The Desktop folder (macOS and Linux)
    return os.path.join(os.path.expanduser('~'), 'Desktop')

def create_windows_shortcut():
    env, root = conda_paths()
    folder = os.path.join(os.path.expanduser('~'), '.apscale_nanopore')
    os.makedirs(folder, exist_ok=True)

    # 1) Start script: activate the conda environment, then start APSCALE-Nanopore without a terminal window (pythonw)
    bat_file = os.path.join(folder, 'Start APSCALE-Nanopore.bat')
    with open(bat_file, 'w') as f:
        f.write('@echo off\n')
        f.write('REM Starts APSCALE-Nanopore (created with: apscale_nanopore --shortcut)\n')
        if env:
            f.write(f'call "{os.path.join(root, "Scripts", "activate.bat")}" "{env}"\n')
            f.write('start "" pythonw -m apscale_nanopore gui\n')
        else:
            f.write(f'start "" "{os.path.join(os.path.dirname(sys.executable), "pythonw.exe")}" -m apscale_nanopore gui\n')

    # 2) Shortcuts with the APSCALE-Nanopore icon on the Desktop and in the Start menu (the short terminal window of the .bat stays minimized)
    #    (PowerShell finds the folders, also when the Desktop was moved, e.g. to OneDrive)
    created = []
    for folder_name in ['Desktop', 'Programs']:
        command = (f"$folder = [Environment]::GetFolderPath('{folder_name}'); "
                   "$s = (New-Object -ComObject WScript.Shell).CreateShortcut((Join-Path $folder 'APSCALE-Nanopore.lnk')); "
                   f"$s.TargetPath = '{bat_file}'; "
                   f"$s.IconLocation = '{os.path.join(icon_folder, 'apscale_nanopore_icon.ico')}'; "
                   f"$s.WorkingDirectory = '{os.path.expanduser('~')}'; "
                   "$s.WindowStyle = 7; $s.Description = 'APSCALE-Nanopore'; $s.Save(); Join-Path $folder 'APSCALE-Nanopore.lnk'")
        result = subprocess.run(['powershell', '-NoProfile', '-Command', command], capture_output=True, text=True)
        if result.returncode == 0:
            created.append(result.stdout.strip())
        else:
            print(result.stderr)
    return [bat_file] + created

def create_mac_app():
    env, root = conda_paths()
    created = []
    for folder in [os.path.join(os.path.expanduser('~'), 'Applications'), desktop_folder()]:
        app = os.path.join(folder, 'APSCALE-Nanopore.app')
        os.makedirs(os.path.join(app, 'Contents', 'MacOS'), exist_ok=True)
        os.makedirs(os.path.join(app, 'Contents', 'Resources'), exist_ok=True)

        # 1) Start script: activate the conda environment and start APSCALE-Nanopore
        script = os.path.join(app, 'Contents', 'MacOS', 'APSCALE-Nanopore')
        with open(script, 'w') as f:
            f.write('#!/bin/bash\n')
            f.write('# Starts APSCALE-Nanopore (created with: apscale_nanopore --shortcut)\n')
            if env:
                f.write(f'source "{os.path.join(root, "etc", "profile.d", "conda.sh")}"\n')
                f.write(f'conda activate "{env}"\n')
                f.write('exec python -m apscale_nanopore gui\n')
            else:
                f.write(f'exec "{sys.executable}" -m apscale_nanopore gui\n')
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

        # 2) Icon and app information (name, icon)
        with open(os.path.join(icon_folder, 'apscale_nanopore_icon.icns'), 'rb') as source, open(os.path.join(app, 'Contents', 'Resources', 'apscale_nanopore_icon.icns'), 'wb') as target:
            target.write(source.read())
        with open(os.path.join(app, 'Contents', 'Info.plist'), 'w') as f:
            f.write('''<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>APSCALE-Nanopore</string>
    <key>CFBundleDisplayName</key><string>APSCALE-Nanopore</string>
    <key>CFBundleIdentifier</key><string>de.uni-trier.apscale-nanopore</string>
    <key>CFBundleExecutable</key><string>APSCALE-Nanopore</string>
    <key>CFBundleIconFile</key><string>apscale_nanopore_icon.icns</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleVersion</key><string>2</string>
</dict>
</plist>
''')
        created.append(app)
    return created

def create_linux_shortcut():
    env, root = conda_paths()

    # 1) Start script: activate the conda environment and start APSCALE-Nanopore
    folder = os.path.join(os.path.expanduser('~'), '.apscale_nanopore')
    os.makedirs(folder, exist_ok=True)
    script = os.path.join(folder, 'start_apscale_nanopore.sh')
    with open(script, 'w') as f:
        f.write('#!/bin/bash\n')
        f.write('# Starts APSCALE-Nanopore (created with: apscale_nanopore --shortcut)\n')
        if env:
            f.write(f'source "{os.path.join(root, "etc", "profile.d", "conda.sh")}"\n')
            f.write(f'conda activate "{env}"\n')
            f.write('exec python -m apscale_nanopore gui\n')
        else:
            f.write(f'exec "{sys.executable}" -m apscale_nanopore gui\n')
    os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    # 2) Entries in the app menu and on the Desktop
    text = ('[Desktop Entry]\nType=Application\nName=APSCALE-Nanopore\nComment=Metabarcoding pipeline for Oxford Nanopore data\n'
            f'Exec="{script}"\nIcon={os.path.join(icon_folder, "apscale_nanopore_icon.png")}\nTerminal=false\nCategories=Science;\n')
    created = []
    for folder in [os.path.join(os.path.expanduser('~'), '.local', 'share', 'applications'), desktop_folder()]:
        if not os.path.isdir(folder) and 'Desktop' in folder:
            continue # no Desktop folder (e.g. on a server)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, 'APSCALE-Nanopore.desktop')
        with open(path, 'w') as f:
            f.write(text)
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
        created.append(path)
    return [script] + created

def create_shortcut():
    # Creates the shortcut for the current operating system and returns the created files
    if os.name == 'nt':
        return create_windows_shortcut()
    if sys.platform == 'darwin':
        return create_mac_app()
    return create_linux_shortcut()
