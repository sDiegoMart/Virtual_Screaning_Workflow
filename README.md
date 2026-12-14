# AutoDock Vina Virtual Screening Pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25209761.svg)](https://doi.org/10.5281/zenodo.25209761)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)


A Python-based, fully automated pipeline—available via **CLI** or **Desktop GUI (`VinaScreeningStudio`)**—for ligand preparation, pure-Python receptor parameterization, virtual screening, and result analysis using AutoDock Vina.

This workflow seamlessly takes you from a raw SMILES CSV file and a PDB structure (local or RCSB PDB ID) to fully processed, ranked docking results, automated environment provisioning via Conda, standalone portable executables, and publication-ready outputs.

---

## Features

- **Desktop Graphical User Interface (`gui_pipeline.py`) & Portable Executable (`build_portable.py`)**:
  - Intuitive Tkinter GUI to manage projects, browse ligand CSVs, inspect PDB structures, configure grid boxes, and monitor real-time execution logs.
  - One-command PyInstaller builder (`build_portable.py`) that bundles Python, RDKit, Meeko, BioPython, Matplotlib, and the official AutoDock Vina binary into a standalone portable executable (`VinaScreeningStudio.exe`) with silent background execution (`CREATE_NO_WINDOW` on Windows).
- **Automated Master Orchestration (`main.py`)**: Run the entire pipeline sequentially from the terminal or execute individual modular scripts step-by-step.
- **Pure-Python Receptor Preparation (`prepare_receptor.py`)**:
  - Fetches structures directly from RCSB PDB or loads local `.pdb` files without external Open Babel CLI dependencies.
  - Interactive or GUI-based **chain filtering** (keep all protein chains or specific subsets such as `A,B`) while removing waters/solvents and retaining catalytic metal ions (`Zn`, `Mg`, `Mn`, `Ca`, `Fe`, `Cu`, `Co`, `Ni`).
  - Builds **explicit 3D polar hydrogens (`HD`)** on backbone amides and polar/charged side chains (`SER`, `THR`, `TYR`, `CYS`, `TRP`, `HIS`, `ASN`, `GLN`, `LYS`, `ARG`).
  - Assigns **united-atom Kollman** or **RDKit Gasteiger–Marsili** partial charges and AutoDock4/Vina atom types, exporting a full charge and polar-hydrogen audit in `receptor_info.json`.
  - Automatically eliminates incompatible ligand-torsion tags (`ROOT`, `ENDROOT`, `BRANCH`, `ENDBRANCH`, `TORSDOF`) to guarantee rigid-receptor compatibility in AutoDock Vina.
- **Automatic or Manual Grid Box Configuration**:
  - **Co-crystallized Ligand Auto-Detection**: Inspects PDB heteroatoms (filtering out waters, ions, and crystallization buffers), computes the ligand centroid (`center_x`, `center_y`, `center_z`), and sets box dimensions (`size_x`, `size_y`, `size_z`) using a customizable margin (in $\text{\AA}$).
  - **Manual Grid Box**: Allows full manual entry of center coordinates, box dimensions, `exhaustiveness`, `num_modes`, and `energy_range`.
- **Ligand Preparation (`prepare_ligands.py`)**: 3D conformer generation and UFF energy minimization using RDKit, followed by PDBQT conversion using Meeko.
- **Virtual Screening with AutoDock Vina (`docking_screaning.py`)**:
  - Automatically resolves bundled portable (`sys._MEIPASS/bin_vina`), local (`bin_vina/`), or system `PATH` AutoDock Vina binaries.
  - Live progress monitoring using `tqdm`, per-ligand log capture, and incremental progress tracking (`screening_progress.csv`).
- **Result Analysis & Reporting (`docking_out.py`)**:
  - Complete ranking by binding affinity energy (`screening_results.csv`).
  - Automated extraction of Top 100 hit structures to `top100_structures/`.
  - High-resolution affinity distribution histogram (`affinity_histogram.png`, 300 DPI).
  - Comprehensive statistical summary report (`docking_statistics.txt`).

---

## Requirements

### Option 1: Standalone Portable Executable (No Installation Required)
- Download or build `VinaScreeningStudio.exe` (see [Building the Portable Executable](#building-the-portable-executable)).
- No Python, Conda, or external binary installation is needed on the target machine.

### Option 2: Running from Source (Python / Conda)
- Python 3.10+ (3.11 recommended)
- Conda / Miniconda / Anaconda
- AutoDock Vina executable (`vina` or `vina.exe` in `bin_vina/` or system `PATH`)

### Core Python Dependencies
```text
rdkit
meeko
vina
pandas
numpy
requests
biopython
matplotlib
tqdm
pyinstaller
```

---

## Installation

1. **Clone the repository**:
   ```bash
   git clone https://github.com/sDiegoMart/Virtual_Screaning_Workflow.git
   cd Virtual_Screaning_Workflow
   ```

2. **Initialize the project and Conda environment**:
   ```bash
   python setup.py
   conda env create -f <project_name>/environment.yml
   conda activate vina_pipeline
   ```
   *(Or run `python main.py` to handle setup, Conda environment creation/verification, and CLI pipeline execution automatically).*

---

## Workflow & Execution

The pipeline can be executed in three ways:

### Option A: Desktop Graphical Interface (Recommended for Interactive Use)

Launch the GUI from your Conda environment:
```bash
python gui_pipeline.py
```
1. **Create or Load Project**: Initialize a new workspace or open an existing `project_config.json`.
2. **Load Ligands CSV**: Select a `.csv` file containing `id_ligand` and `smiles` columns.
3. **Configure Receptor & Grid Box**:
   - Enter an RCSB **PDB ID** (e.g., `7TLY`) or browse for a local `.pdb` file, then click **Inspect PDB / Ligands**.
   - Choose which chains to keep (`ALL` or comma-separated IDs like `A,B`) and select **Kollman** or **Gasteiger** partial charges.
   - Select **Automatic from co-crystallized PDB ligand** (with adjustable $\text{\AA}$ margin) or **Manual** coordinates/dimensions.
4. **Run**: Click **Run Full Pipeline** or execute each stage individually while monitoring live logs.

### Option B: Master Automated CLI Execution

```bash
python main.py
```

### Option C: Step-by-Step Modular CLI Execution

```text
setup.py
   ↓
prepare_ligands.py
   ↓
prepare_receptor.py
   ↓
docking_screaning.py
   ↓
docking_out.py
```

---

## Building the Portable Executable

To package the entire GUI, scientific libraries, and AutoDock Vina engine into a standalone portable application:

1. Activate your environment and ensure PyInstaller is installed:
   ```bash
   conda activate vina_pipeline
   pip install pyinstaller
   ```

2. Run the automated builder script (downloads the official AutoDock Vina binary into `bin_vina/` if not already present):
   ```bash
   python build_portable.py
   ```

3. Or build a single-file executable (`--onefile`) directly from the root directory:
   - **Windows (PowerShell/CMD)**:
     ```powershell
     python -m PyInstaller --noconfirm --clean --windowed --onefile --name "VinaScreeningStudio" --add-binary "bin_vina/vina.exe;bin_vina" --collect-all numpy --collect-all pandas --collect-all rdkit --collect-all meeko --collect-all Bio --hidden-import prepare_receptor --hidden-import docking_screaning --hidden-import docking_out gui_pipeline.py
     ```
   - **Linux / macOS**:
     ```bash
     python -m PyInstaller --noconfirm --clean --windowed --onefile --name "VinaScreeningStudio" --add-binary "bin_vina/vina:bin_vina" --collect-all numpy --collect-all pandas --collect-all rdkit --collect-all meeko --collect-all Bio --hidden-import prepare_receptor --hidden-import docking_screaning --hidden-import docking_out gui_pipeline.py
     ```

The resulting portable binary will be generated in `dist/VinaScreeningStudio.exe` (Windows) or `dist/VinaScreeningStudio` (Linux/macOS).

---

## Pipeline Modules & Outputs

### 1. Project Setup (`setup.py`)
Generates the project directory hierarchy, `environment.yml`, `project_config.json`, and `dependencies_report.txt`.

```text
<project_name>/
├── ligands_docking/
├── receptor_docking/
├── docking_poses/
├── docking_log/
├── results/
├── test/
├── environment.yml
└── project_config.json
```

### 2. Ligand Preparation (`prepare_ligands.py`)
Converts SMILES strings into 3D UFF-optimized conformers and writes PDBQT files via Meeko.

**Input CSV format**:
```csv
id_ligand,smiles
LIG001,CCO
LIG002,CCN
LIG003,c1ccccc1
```

**Output**:
- `<project_name>/ligands_docking/*.pdbqt`
- `<project_name>/ligands_metadata.csv`

### 3. Receptor Preparation (`prepare_receptor.py`)
Processes receptors in pure Python (BioPython + RDKit):
1. Filters selected protein chains and retains catalytic metal ions while discarding water/solvent heteroatoms.
2. Constructs ideal 3D coordinates for polar hydrogens (`HD`) on backbone amides and polar/ionizable side chains.
3. Assigns **Kollman** or **Gasteiger** partial charges and AutoDock atom types, saving a full charge audit in `receptor_info.json`.
4. Writes `conf.txt` with grid box coordinates, dimensions, and Vina sampling parameters.

**Output**:
```text
<project_name>/receptor_docking/
├── receptor_original.pdb
├── receptor_cleaned.pdb
├── receptor.pdbqt
├── conf.txt
└── receptor_info.json
```

### 4. Virtual Screening (`docking_screaning.py`)
Detects prepared ligands, `receptor.pdbqt`, and `conf.txt`, resolves the AutoDock Vina binary (bundled, local, or PATH), and executes docking silently without spawning console pop-up windows on Windows.

**Output**:
```text
<project_name>/docking_poses/*_out.pdbqt
<project_name>/docking_log/*.log
<project_name>/results/screening_summary.csv
```

### 5. Result Analysis (`docking_out.py`)
Extracts Mode 1 binding affinities, merges them with ligand metadata, ranks compounds, copies the top 100 poses, and generates summary charts and statistics.

**Generated Files**:
```text
<project_name>/results/
├── screening_results.csv      # Full dataset ranked by binding affinity (kcal/mol)
├── top100_hits.csv            # Top 100 highest-affinity compounds
├── docking_statistics.txt     # Total, successful, failed dockings, min, max, mean, median, SD
├── affinity_histogram.png     # 300 DPI binding affinity distribution histogram
└── top100_structures/         # Copied PDBQT pose files for the top 100 compounds
```

---

## Validation Case Study: `test_covid`

A complete benchmark dataset is included in the `test_covid` directory:

- **Target Receptor**: SARS-CoV-2 Main Protease / Mpro (**PDB ID: 7TLY**).
- **Ligand Dataset**: 5 reference antiviral compounds in SMILES format (`ligands_test.csv`).
- **Benchmark Results**:
  - `prepare_receptor.py` downloaded `7TLY.pdb`, filtered non-protein heteroatoms, built explicit 3D polar hydrogens (`HD`), and assigned partial charges without external Open Babel dependencies.
  - `prepare_ligands.py` generated 5/5 3D conformers and PDBQT structures via RDKit and Meeko.
  - `docking_screaning.py` and `docking_out.py` completed screening and generated ranked tables, top structures, and 300 DPI affinity histograms inside `test_covid/results/`.

---

## Repository Structure

```text
Virtual_Screaning_Workflow/
├── gui_pipeline.py          # Tkinter Desktop GUI (auto/manual box, chain & charge selector)
├── build_portable.py        # Automated PyInstaller portable executable builder
├── main.py                  # Master CLI pipeline orchestrator
├── setup.py                 # Project folder & Conda environment generator
├── prepare_ligands.py       # SMILES -> 3D RDKit conformers -> Meeko PDBQT
├── prepare_receptor.py      # Pure-Python PDB cleaner, 3D polar HD builder & Kollman/Gasteiger PDBQT
├── docking_screaning.py     # AutoDock Vina batch screening engine
├── docking_out.py           # Affinity ranking, Top 100 extraction, statistics & 300 DPI plots
├── bin_vina/                # Local/bundled AutoDock Vina binary directory
├── ligands_test.csv         # Sample SMILES input dataset
├── test_covid/              # Validated SARS-CoV-2 Mpro (7TLY) benchmark project
├── LICENSE                  # Apache-2.0 License
└── README.md                # Documentation
```

---

## Citation

If you use this pipeline in your research, please cite:
- **AutoDock Vina**: Trott, O., & Olson, A. J. (2010). AutoDock Vina: improving the speed and accuracy of docking. *Journal of Computational Chemistry*, 31(2), 455–461.
- **RDKit**: Landrum, G. RDKit: Open-source cheminformatics. https://www.rdkit.org
- **Meeko**: Forli Lab, Scripps Research. Meeko: Preparation of small molecules for AutoDock. https://github.com/forlilab/Meeko
- **Biopython**: Cock, P. J., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.

---

### Authors & Affiliations

- **Diego Martínez** — Departamento de Microbiología, Facultad de Medicina, Universidad Autónoma de San Luis Potosí (UASLP), San Luis Potosí, Mexico.
- **Sofía Bernal-Silva** — Departamento de Microbiología, Facultad de Medicina, Universidad Autónoma de San Luis Potosí (UASLP), San Luis Potosí, Mexico.
- **Luis Adrián De Jesús-González** — Unidad de Investigación Biomédica de Zacatecas, Instituto Mexicano del Seguro Social, Zacatecas, Mexico.


## License

Apache-2.0 License

## Citation

If you use **VinaScreeningStudio** or this virtual screening workflow in your research, please cite:

> Martínez, D., Bernal-Silva, S., & De Jesús-González, L. A. (2026). *VinaScreeningStudio: Automated Python Pipeline and Desktop GUI for AutoDock Vina Virtual Screening* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25209761

```bibtex
@software{martinez_vinascreeningstudio_2026,
  author       = {Martínez, Diego and Bernal-Silva, Sofía and De Jesús-González, Luis Adrián},
  title        = {{VinaScreeningStudio: Automated Python Pipeline and Desktop GUI for AutoDock Vina Virtual Screening}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25209761},
  url          = {[https://doi.org/10.5281/zenodo.25209761](https://doi.org/10.5281/zenodo.25209761)}
}
