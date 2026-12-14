#!/usr/bin/env python3

"""
build_portable.py

Builds a standalone portable desktop executable of the AutoDock Vina Virtual Screening GUI
using PyInstaller, bundling:
  - Python runtime + Tkinter GUI + RDKit + Meeko + BioPython + Pandas + Matplotlib
  - Official AutoDock Vina binary (vina.exe on Windows, vina on Linux/macOS)
"""

import json
import os
import platform
import shutil
import stat
import subprocess
import sys
import urllib.request
from pathlib import Path


def ensure_pyinstaller():
    try:
        import PyInstaller  # noqa: F401
    except ImportError:
        print("Installing PyInstaller...")
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyinstaller"], check=True)


def ensure_vina_binary(bin_dir: Path) -> Path:
    sistema = platform.system()
    arq = platform.machine().lower()
    exe_name = "vina.exe" if sistema == "Windows" else "vina"
    vina_path = bin_dir / exe_name

    if vina_path.exists():
        return vina_path

    # Check if already available in Conda / system PATH
    found = shutil.which(exe_name)
    if found:
        shutil.copy2(found, vina_path)
        if sistema != "Windows":
            vina_path.chmod(vina_path.stat().st_mode | stat.S_IEXEC)
        return vina_path

    print("Downloading official AutoDock Vina binary from GitHub Releases...")
    api_url = "https://api.github.com/repos/ccsb-scripps/AutoDock-Vina/releases/latest"
    req = urllib.request.Request(api_url, headers={"User-Agent": "VinaPortableBuilder/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        release = json.loads(resp.read().decode("utf-8"))

    chosen = None
    for asset in release.get("assets", []):
        name = asset["name"].lower()
        if name.endswith((".tar.gz", ".zip", ".sha256")):
            continue
        if sistema == "Windows" and "win" in name and name.endswith(".exe"):
            chosen = asset
            break
        elif sistema == "Linux" and "linux" in name and ("x86_64" in name or "64" in name):
            chosen = asset
            break
        elif sistema == "Darwin" and "mac" in name:
            if ("arm64" in arq or "aarch64" in arq) and ("arm64" in name or "aarch64" in name):
                chosen = asset
                break
            elif "x86_64" in arq and "x86_64" in name:
                chosen = asset
                break

    if not chosen:
        raise RuntimeError(f"Could not find precompiled Vina binary for {sistema} ({arq}).")

    urllib.request.urlretrieve(chosen["browser_download_url"], vina_path)
    if sistema != "Windows":
        vina_path.chmod(vina_path.stat().st_mode | stat.S_IEXEC)
    return vina_path


def main():
    root = Path(__file__).resolve().parent
    bin_dir = root / "bin_vina"
    bin_dir.mkdir(exist_ok=True)

    ensure_pyinstaller()
    vina_bin = ensure_vina_binary(bin_dir)
    print(f"[OK] Vina binary ready to bundle: {vina_bin}")

    sep = ";" if platform.system() == "Windows" else ":"
    add_binary_arg = f"{vina_bin}{sep}bin_vina"

    cmd = [
        sys.executable,
        "-m",
        "PyInstaller",
        "--noconfirm",
        "--clean",
        "--windowed",
        "--onedir",
        "--name",
        "VinaScreeningStudio",
        "--add-binary",
        add_binary_arg,
        "--collect-data",
        "rdkit",
        "--collect-data",
        "meeko",
        "--hidden-import",
        "prepare_receptor",
        "--hidden-import",
        "docking_screaning",
        "--hidden-import",
        "docking_out",
        "gui_pipeline.py",
    ]

    print("\nRunning PyInstaller (this takes ~1-3 minutes)...\n")
    subprocess.run(cmd, cwd=str(root), check=True)

    dist_folder = root / "dist" / "VinaScreeningStudio"
    print("\n========================================================")
    print(" Portable Executable Created Successfully!")
    print("========================================================")
    print(f"Folder : {dist_folder}")
    print("Tip    : Zip the 'VinaScreeningStudio' folder to share it.")


if __name__ == "__main__":
    main()