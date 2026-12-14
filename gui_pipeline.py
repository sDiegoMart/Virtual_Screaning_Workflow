#!/usr/bin/env python3

"""
gui_pipeline.py

Graphical User Interface (Tkinter) for the AutoDock Vina Virtual Screening Pipeline.
Features:
  - Project creation or loading (project_config.json).
  - Ligand CSV selection, validation, and 3D PDBQT preparation (RDKit + Meeko).
  - Receptor loading (Local PDB or RCSB PDB ID download), chain selection,
    and polar hydrogens (HD) + Kollman/Gasteiger charge parameterization.
  - Automatic Grid Box calculation from co-crystallized PDB ligand OR manual coordinates/size.
  - Full or step-by-step execution with real-time console log.
"""

import contextlib
from email.mime import text
import io
import json
import re
import shutil
import subprocess
import sys
import threading
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext, ttk

import numpy as np
import pandas as pd
import requests
from Bio.PDB import PDBIO, PDBParser
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

# Import receptor preparation core from prepare_receptor.py
from prepare_receptor import (
    ChainReceptorSelector,
    convert_cleaned_pdb_to_pdbqt,
    download_pdb,
    save_conf_file,
)

RDLogger.DisableLog("rdApp.*")

SOLVENT_AND_ION_EXCLUSIONS = {
    "HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "ACT",
    "CL", "NA", "MG", "ZN", "CA", "K", "FE", "FE2", "MN", "CU", "NI", "CO",
    "BR", "I", "NH4", "CIT", "TRS", "MES", "HEPES", "MPD",
}


def detect_pdb_ligands_and_chains(pdb_path: Path) -> tuple[list[str], list[dict]]:
    """Inspect a PDB structure to detect protein chains and organic co-crystallized ligands."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("inspect", str(pdb_path))
    model = structure[0]

    chains = []
    ligands = []

    for chain in model:
        has_protein = False
        for res in chain:
            hetflag = res.id[0]
            resname = res.get_resname().strip().upper()
            if hetflag == " ":
                has_protein = True
            elif hetflag.startswith("H_") and resname not in SOLVENT_AND_ION_EXCLUSIONS:
                heavy_atoms = [a for a in res.get_atoms() if (a.element or "").strip().upper() != "H"]
                if len(heavy_atoms) >= 6:
                    coords = np.array([a.get_coord() for a in heavy_atoms], dtype=float)
                    center = coords.mean(axis=0)
                    span = coords.max(axis=0) - coords.min(axis=0)
                    ligands.append({
                        "label": f"{resname} (Cadena {chain.id}, Res {res.id[1]}, {len(heavy_atoms)} átomos)",
                        "resname": resname,
                        "chain": chain.id,
                        "resseq": res.id[1],
                        "n_atoms": len(heavy_atoms),
                        "center": center,
                        "span": span,
                    })
        if has_protein:
            chains.append(chain.id)

    ligands.sort(key=lambda x: x["n_atoms"], reverse=True)
    return chains, ligands


class VinaScreeningGUI(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("AutoDock Vina — Virtual Screening Workflow")
        self.geometry("980x780")
        self.minsize(900, 720)

        self.detected_ligands: list[dict] = []
        self.current_pdb_path: Path | None = None
        self.is_running = False

        self._init_variables()
        self._build_ui()
        self._autoload_existing_project()

    def _init_variables(self):
        # Project
        self.var_project_name = tk.StringVar(value="VS_Project")
        self.var_project_status = tk.StringVar(value="Sin proyecto cargado")

        # Ligands
        self.var_csv_path = tk.StringVar()
        self.var_csv_info = tk.StringVar(value="Ningún archivo CSV seleccionado")

        # Receptor source
        self.var_rec_source = tk.StringVar(value="pdb_id")
        self.var_pdb_id = tk.StringVar(value="7TLY")
        self.var_pdb_file = tk.StringVar()
        self.var_chains = tk.StringVar(value="ALL")
        self.var_charge_model = tk.StringVar(value="kollman")

        # Grid Box mode
        self.var_box_mode = tk.StringVar(value="auto")
        self.var_selected_ligand = tk.StringVar()
        self.var_box_margin = tk.StringVar(value="10.0")

        self.var_cx = tk.StringVar(value="0.000")
        self.var_cy = tk.StringVar(value="0.000")
        self.var_cz = tk.StringVar(value="0.000")
        self.var_sx = tk.StringVar(value="20.0")
        self.var_sy = tk.StringVar(value="20.0")
        self.var_sz = tk.StringVar(value="20.0")

        # Vina params
        self.var_exhaustiveness = tk.StringVar(value="8")
        self.var_num_modes = tk.StringVar(value="9")
        self.var_energy_range = tk.StringVar(value="3")

    def _build_ui(self):
        style = ttk.Style(self)
        if "clam" in style.theme_names():
            style.theme_use("clam")

        container = ttk.Frame(self, padding=12)
        container.pack(fill="both", expand=True)

        # ----------------------------------------------------------
        # 1. PROYECTO
        # ----------------------------------------------------------
        frm_proj = ttk.LabelFrame(container, text=" 1. Proyecto de Trabajo ", padding=10)
        frm_proj.pack(fill="x", pady=(0, 8))

        ttk.Label(frm_proj, text="Nombre del proyecto:").grid(row=0, column=0, sticky="w", padx=(0, 6))
        ttk.Entry(frm_proj, textvariable=self.var_project_name, width=28).grid(row=0, column=1, sticky="w", padx=(0, 8))
        ttk.Button(frm_proj, text="Crear / Inicializar Proyecto", command=self.on_create_project).grid(row=0, column=2, padx=4)
        ttk.Button(frm_proj, text="Cargar Existente...", command=self.on_load_project).grid(row=0, column=3, padx=4)
        ttk.Label(frm_proj, textvariable=self.var_project_status, foreground="#1565C0").grid(row=0, column=4, sticky="w", padx=12)

        # ----------------------------------------------------------
        # 2. LIGANDOS (CSV)
        # ----------------------------------------------------------
        frm_lig = ttk.LabelFrame(container, text=" 2. Biblioteca de Ligandos (CSV con columnas: id_ligand, smiles) ", padding=10)
        frm_lig.pack(fill="x", pady=(0, 8))

        ttk.Label(frm_lig, text="Archivo CSV:").grid(row=0, column=0, sticky="w", padx=(0, 6))
        ttk.Entry(frm_lig, textvariable=self.var_csv_path, width=58).grid(row=0, column=1, sticky="we", padx=(0, 6))
        ttk.Button(frm_lig, text="Examinar CSV...", command=self.on_browse_csv).grid(row=0, column=2, padx=4)
        ttk.Label(frm_lig, textvariable=self.var_csv_info, foreground="#2E7D32").grid(row=1, column=1, columnspan=2, sticky="w", pady=(4, 0))
        frm_lig.columnconfigure(1, weight=1)

        # ----------------------------------------------------------
        # 3. RECEPTOR Y GRID BOX
        # ----------------------------------------------------------
        frm_rec = ttk.LabelFrame(container, text=" 3. Receptor y Configuración de Grid Box ", padding=10)
        frm_rec.pack(fill="x", pady=(0, 8))

        # Source selection
        src_row = ttk.Frame(frm_rec)
        src_row.pack(fill="x", pady=(0, 6))

        ttk.Radiobutton(
            src_row, text="Descargar por PDB ID:", variable=self.var_rec_source, value="pdb_id", command=self._toggle_source_fields
        ).pack(side="left")
        self.ent_pdb_id = ttk.Entry(src_row, textvariable=self.var_pdb_id, width=10)
        self.ent_pdb_id.pack(side="left", padx=(4, 16))

        ttk.Radiobutton(
            src_row, text="Archivo PDB local:", variable=self.var_rec_source, value="local", command=self._toggle_source_fields
        ).pack(side="left")
        self.ent_pdb_file = ttk.Entry(src_row, textvariable=self.var_pdb_file, width=36, state="disabled")
        self.ent_pdb_file.pack(side="left", padx=(4, 6))
        self.btn_browse_pdb = ttk.Button(src_row, text="Examinar...", command=self.on_browse_pdb, state="disabled")
        self.btn_browse_pdb.pack(side="left", padx=(0, 10))

        ttk.Button(src_row, text="Inspeccionar PDB / Ligandos", command=self.on_inspect_pdb).pack(side="right")

        # Chains & Charges
        opt_row = ttk.Frame(frm_rec)
        opt_row.pack(fill="x", pady=(0, 8))

        ttk.Label(opt_row, text="Cadenas a conservar (ALL o ej. A,B):").pack(side="left")
        ttk.Entry(opt_row, textvariable=self.var_chains, width=14).pack(side="left", padx=(6, 20))

        ttk.Label(opt_row, text="Modelo de cargas (+ Hidrógenos polares HD):").pack(side="left")
        ttk.Radiobutton(opt_row, text="Kollman", variable=self.var_charge_model, value="kollman").pack(side="left", padx=(6, 8))
        ttk.Radiobutton(opt_row, text="Gasteiger", variable=self.var_charge_model, value="gasteiger").pack(side="left")

        # Grid Box Mode (Auto from PDB ligand vs Manual)
        box_mode_row = ttk.Frame(frm_rec)
        box_mode_row.pack(fill="x", pady=(2, 6))

        ttk.Label(box_mode_row, text="Definición de Grid Box:", font=("TkDefaultFont", 9, "bold")).pack(side="left", padx=(0, 10))
        ttk.Radiobutton(
            box_mode_row,
            text="Automática desde ligando co-cristalizado del PDB",
            variable=self.var_box_mode,
            value="auto",
            command=self._toggle_box_mode,
        ).pack(side="left", padx=(0, 14))
        ttk.Radiobutton(
            box_mode_row,
            text="Manual (coordenadas y tamaño personalizados)",
            variable=self.var_box_mode,
            value="manual",
            command=self._toggle_box_mode,
        ).pack(side="left")

        # Auto ligand selector row
        auto_row = ttk.Frame(frm_rec)
        auto_row.pack(fill="x", pady=(0, 6))

        ttk.Label(auto_row, text="Ligando en PDB:").pack(side="left")
        self.cmb_ligands = ttk.Combobox(auto_row, textvariable=self.var_selected_ligand, state="readonly", width=44)
        self.cmb_ligands.pack(side="left", padx=(6, 14))
        self.cmb_ligands.bind("<<ComboboxSelected>>", lambda e: self._recalculate_auto_box())

        ttk.Label(auto_row, text="Margen extra por eje (Å):").pack(side="left")
        self.ent_margin = ttk.Entry(auto_row, textvariable=self.var_box_margin, width=7)
        self.ent_margin.pack(side="left", padx=(6, 8))
        self.btn_recalc = ttk.Button(auto_row, text="Recalcular Caja", command=self._recalculate_auto_box)
        self.btn_recalc.pack(side="left")

        # Coordinates & Size Grid
        grid_coords = ttk.Frame(frm_rec)
        grid_coords.pack(fill="x", pady=(4, 2))

        fields = [
            ("center_x:", self.var_cx),
            ("center_y:", self.var_cy),
            ("center_z:", self.var_cz),
            ("size_x (Å):", self.var_sx),
            ("size_y (Å):", self.var_sy),
            ("size_z (Å):", self.var_sz),
        ]
        self.box_entries = []
        for idx, (lbl, var) in enumerate(fields):
            ttk.Label(grid_coords, text=lbl).grid(row=0, column=idx * 2, sticky="e", padx=(4, 2))
            ent = ttk.Entry(grid_coords, textvariable=var, width=9)
            ent.grid(row=0, column=idx * 2 + 1, sticky="w", padx=(0, 8))
            self.box_entries.append(ent)

        # Vina extra parameters
        vina_row = ttk.Frame(frm_rec)
        vina_row.pack(fill="x", pady=(6, 0))
        for idx, (lbl, var) in enumerate([
            ("exhaustiveness:", self.var_exhaustiveness),
            ("num_modes:", self.var_num_modes),
            ("energy_range:", self.var_energy_range),
        ]):
            ttk.Label(vina_row, text=lbl).grid(row=0, column=idx * 2, sticky="e", padx=(4, 4))
            ttk.Entry(vina_row, textvariable=var, width=7).grid(row=0, column=idx * 2 + 1, sticky="w", padx=(0, 16))

        self._toggle_box_mode()

        # ----------------------------------------------------------
        # 4. BOTONES DE EJECUCIÓN
        # ----------------------------------------------------------
        frm_actions = ttk.LabelFrame(container, text=" 4. Ejecución del Workflow ", padding=10)
        frm_actions.pack(fill="x", pady=(0, 8))

        self.btn_run_all = ttk.Button(frm_actions, text="▶ Ejecutar Pipeline Completo", command=self.on_run_full_pipeline)
        self.btn_run_all.pack(side="left", padx=(0, 12))

        self.btn_step_lig = ttk.Button(frm_actions, text="1. Preparar Ligandos", command=self.on_run_prepare_ligands)
        self.btn_step_lig.pack(side="left", padx=4)

        self.btn_step_rec = ttk.Button(frm_actions, text="2. Preparar Receptor", command=self.on_run_prepare_receptor)
        self.btn_step_rec.pack(side="left", padx=4)

        self.btn_step_dock = ttk.Button(frm_actions, text="3. Correr Docking (Vina)", command=self.on_run_docking)
        self.btn_step_dock.pack(side="left", padx=4)

        self.btn_step_out = ttk.Button(frm_actions, text="4. Analizar Resultados", command=self.on_run_analysis)
        self.btn_step_out.pack(side="left", padx=4)

        self.progress = ttk.Progressbar(frm_actions, mode="indeterminate", length=140)
        self.progress.pack(side="right", padx=(8, 0))

        # ----------------------------------------------------------
        # 5. CONSOLA DE REGISTRO EN VIVO
        # ----------------------------------------------------------
        frm_log = ttk.LabelFrame(container, text=" Registro de Ejecución ", padding=8)
        frm_log.pack(fill="both", expand=True)

        self.txt_log = scrolledtext.ScrolledText(frm_log, height=14, font=("Consolas", 9), state="disabled", bg="#1E1E1E", fg="#E0E0E0")
        self.txt_log.pack(fill="both", expand=True)

    # ==========================================================
    # UI STATE & LOGGING HELPERS
    # ==========================================================

    def log(self, message: str):
        def _append():
            self.txt_log.configure(state="normal")
            self.txt_log.insert("end", message + "\n")
            self.txt_log.see("end")
            self.txt_log.configure(state="disabled")
        self.after(0, _append)

    def _set_busy(self, busy: bool):
        def _update():
            self.is_running = busy
            state = "disabled" if busy else "normal"
            for btn in (self.btn_run_all, self.btn_step_lig, self.btn_step_rec, self.btn_step_dock, self.btn_step_out):
                btn.configure(state=state)
            if busy:
                self.progress.start(12)
            else:
                self.progress.stop()
        self.after(0, _update)

    def _toggle_source_fields(self):
        if self.var_rec_source.get() == "pdb_id":
            self.ent_pdb_id.configure(state="normal")
            self.ent_pdb_file.configure(state="disabled")
            self.btn_browse_pdb.configure(state="disabled")
        else:
            self.ent_pdb_id.configure(state="disabled")
            self.ent_pdb_file.configure(state="normal")
            self.btn_browse_pdb.configure(state="normal")

    def _toggle_box_mode(self):
        is_auto = self.var_box_mode.get() == "auto"
        self.cmb_ligands.configure(state="readonly" if is_auto else "disabled")
        self.ent_margin.configure(state="normal" if is_auto else "disabled")
        self.btn_recalc.configure(state="normal" if is_auto else "disabled")
        for ent in self.box_entries:
            ent.configure(state="readonly" if is_auto else "normal")
        if is_auto and self.detected_ligands:
            self._recalculate_auto_box()

    # ==========================================================
    # PROJECT MANAGEMENT
    # ==========================================================

    def _autoload_existing_project(self):
        configs = sorted(Path(".").glob("*/project_config.json"))
        if configs:
            with open(configs[0], encoding="utf-8") as f:
                cfg = json.load(f)
            self.var_project_name.set(cfg["project_name"])
            self.var_project_status.set(f"Activo: {cfg['project_name']}")
            self.log(f"[INFO] Proyecto existente detectado: {cfg['project_path']}")

    def _ensure_project_dir(self) -> Path:
        proj_name = self.var_project_name.get().strip()
        if not proj_name:
            raise ValueError("Ingresa un nombre válido para el proyecto.")
        proj_path = Path(proj_name)
        for folder in ("ligands_docking", "receptor_docking", "docking_poses", "docking_log", "results", "test"):
            (proj_path / folder).mkdir(parents=True, exist_ok=True)

        cfg_file = proj_path / "project_config.json"
        if not cfg_file.exists():
            config = {
                "project_name": proj_name,
                "project_path": str(proj_path.resolve()),
                "directories": {
                    "ligands": "ligands_docking",
                    "receptor": "receptor_docking",
                    "poses": "docking_poses",
                    "logs": "docking_log",
                    "results": "results",
                    "test": "test",
                },
            }
            cfg_file.write_text(json.dumps(config, indent=4), encoding="utf-8")
        self.var_project_status.set(f"Activo: {proj_name}")
        return proj_path

    def on_create_project(self):
        try:
            proj_path = self._ensure_project_dir()
            self.log(f"[OK] Proyecto inicializado en: {proj_path.resolve()}")
        except Exception as e:
            messagebox.showerror("Error de Proyecto", str(e))

    def on_load_project(self):
        selected = filedialog.askopenfilename(
            title="Seleccionar project_config.json",
            filetypes=[("Project Config", "project_config.json"), ("JSON files", "*.json")],
        )
        if not selected:
            return
        with open(selected, encoding="utf-8") as f:
            cfg = json.load(f)
        self.var_project_name.set(cfg["project_name"])
        self.var_project_status.set(f"Activo: {cfg['project_name']}")
        self.log(f"[OK] Proyecto cargado: {cfg['project_path']}")

    # ==========================================================
    # FILE BROWSERS & PDB LIGAND AUTO-DETECTION
    # ==========================================================

    def on_browse_csv(self):
        path = filedialog.askopenfilename(
            title="Seleccionar CSV de ligandos",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )
        if not path:
            return
        self.var_csv_path.set(path)
        try:
            df = pd.read_csv(path)
            if "id_ligand" not in df.columns or "smiles" not in df.columns:
                self.var_csv_info.set("⚠ Faltan columnas requeridas: 'id_ligand' y 'smiles'")
                messagebox.showwarning("Columnas faltantes", "El CSV debe contener las columnas 'id_ligand' y 'smiles'.")
            else:
                self.var_csv_info.set(f"✓ CSV válido: {len(df)} ligandos detectados")
                self.log(f"[INFO] CSV cargado ({len(df)} compuestos): {path}")
        except Exception as e:
            self.var_csv_info.set(f"Error leyendo CSV: {e}")

    def on_browse_pdb(self):
        path = filedialog.askopenfilename(
            title="Seleccionar archivo PDB del receptor",
            filetypes=[("PDB files", "*.pdb"), ("All files", "*.*")],
        )
        if path:
            self.var_pdb_file.set(path)

    def on_inspect_pdb(self):
        def _worker():
            self._set_busy(True)
            try:
                proj_dir = self._ensure_project_dir()
                rec_dir = proj_dir / "receptor_docking"
                original_pdb = rec_dir / "receptor_original.pdb"

                if self.var_rec_source.get() == "pdb_id":
                    pdb_id = self.var_pdb_id.get().strip().upper()
                    if not pdb_id:
                        raise ValueError("Ingresa un PDB ID válido (ej. 7TLY).")
                    self.log(f"[INFO] Descargando {pdb_id} desde RCSB PDB...")
                    download_pdb(pdb_id, original_pdb)
                else:
                    local_pdb = Path(self.var_pdb_file.get().strip())
                    if not local_pdb.exists():
                        raise FileNotFoundError("Selecciona un archivo PDB local válido.")
                    shutil.copy(local_pdb, original_pdb)

                self.current_pdb_path = original_pdb
                chains, ligands = detect_pdb_ligands_and_chains(original_pdb)
                self.detected_ligands = ligands

                self.log(f"[OK] Cadenas proteicas detectadas: {chains}")
                if ligands:
                    for lig in ligands:
                        self.log(f"  • Ligando detectado: {lig['label']} | Centro: {np.round(lig['center'], 3).tolist()}")
                    labels = [l["label"] for l in ligands]
                    self.after(0, lambda: self.cmb_ligands.configure(values=labels))
                    self.after(0, lambda: self.var_selected_ligand.set(labels[0]))
                    self.after(0, self._recalculate_auto_box)
                else:
                    self.log("[AVISO] No se detectaron ligandos orgánicos co-cristalizados. Cambiando a modo manual.")
                    self.after(0, lambda: self.cmb_ligands.configure(values=[]))
                    self.after(0, lambda: self.var_selected_ligand.set(""))
                    self.after(0, lambda: self.var_box_mode.set("manual"))
                    self.after(0, self._toggle_box_mode)
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error al inspeccionar PDB", str(e)))
            finally:
                self._set_busy(False)

        threading.Thread(target=_worker, daemon=True).start()

    def _recalculate_auto_box(self):
        if not self.detected_ligands:
            return
        selected_lbl = self.var_selected_ligand.get()
        lig = next((l for l in self.detected_ligands if l["label"] == selected_lbl), self.detected_ligands[0])
        try:
            margin = float(self.var_box_margin.get())
        except ValueError:
            margin = 10.0

        center = lig["center"]
        size = np.round(lig["span"] + margin, 1)

        self.var_cx.set(f"{center[0]:.3f}")
        self.var_cy.set(f"{center[1]:.3f}")
        self.var_cz.set(f"{center[2]:.3f}")
        self.var_sx.set(f"{size[0]:.1f}")
        self.var_sy.set(f"{size[1]:.1f}")
        self.var_sz.set(f"{size[2]:.1f}")

        self.log(
            f"[BOX AUTO] Ligando {lig['resname']} -> "
            f"Centro=({center[0]:.3f}, {center[1]:.3f}, {center[2]:.3f}) | "
            f"Tamaño=({size[0]:.1f}, {size[1]:.1f}, {size[2]:.1f}) Å"
        )

    # ==========================================================
    # PIPELINE STEPS (CORE EXECUTION)
    # ==========================================================

    def _exec_prepare_ligands(self, proj_dir: Path):
        csv_path = Path(self.var_csv_path.get().strip())
        if not csv_path.exists():
            raise FileNotFoundError("Selecciona un archivo CSV de ligandos válido.")

        df = pd.read_csv(csv_path)
        if "id_ligand" not in df.columns or "smiles" not in df.columns:
            raise ValueError("El CSV debe tener las columnas 'id_ligand' y 'smiles'.")

        ligands_dir = proj_dir / "ligands_docking"
        ligands_dir.mkdir(parents=True, exist_ok=True)
        preparator = MoleculePreparation()

        metadata = []
        success, failed = 0, 0
        self.log(f"\n--- Preparando {len(df)} ligandos desde {csv_path.name} ---")

        for _, row in df.iterrows():
            lig_id = re.sub(r'[<>:"/\\|?*]', "_", str(row["id_ligand"]).strip())
            smi = str(row["smiles"]).strip()
            try:
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    raise ValueError("SMILES inválido")
                mol = Chem.AddHs(mol)
                if AllChem.EmbedMolecule(mol, randomSeed=42) != 0:
                    raise ValueError("Fallo al generar confórmero 3D")
                AllChem.UFFOptimizeMolecule(mol)

                mol_setups = preparator.prepare(mol)
                res = PDBQTWriterLegacy.write_string(mol_setups[0])
                pdbqt_str = res[0] if isinstance(res, tuple) else res

                out_pdbqt = ligands_dir / f"{lig_id}.pdbqt"
                out_pdbqt.write_text(pdbqt_str, encoding="utf-8")

                metadata.append({"id_ligand": lig_id, "smiles": smi, "pdbqt_file": out_pdbqt.name, "status": "SUCCESS"})
                success += 1
            except Exception as exc:
                failed += 1
                metadata.append({"id_ligand": lig_id, "smiles": smi, "pdbqt_file": None, "status": "FAILED"})
                self.log(f"  [FALLO] {lig_id}: {exc}")

        meta_file = proj_dir / "ligands_metadata.csv"
        pd.DataFrame(metadata).to_csv(meta_file, index=False)
        self.log(f"[OK] Ligandos preparados: {success} exitosos, {failed} fallidos -> {meta_file}")

    def _exec_prepare_receptor(self, proj_dir: Path):
        rec_dir = proj_dir / "receptor_docking"
        rec_dir.mkdir(parents=True, exist_ok=True)
        original_pdb = rec_dir / "receptor_original.pdb"

        if self.var_rec_source.get() == "pdb_id":
            pdb_id = self.var_pdb_id.get().strip().upper()
            if not pdb_id:
                raise ValueError("Ingresa un PDB ID válido.")
            self.log(f"\n--- Descargando receptor {pdb_id} ---")
            download_pdb(pdb_id, original_pdb)
        else:
            local_pdb = Path(self.var_pdb_file.get().strip())
            if not local_pdb.exists():
                raise FileNotFoundError("Selecciona un archivo PDB local válido.")
            shutil.copy(local_pdb, original_pdb)

        chains, ligands = detect_pdb_ligands_and_chains(original_pdb)
        self.detected_ligands = ligands

        if self.var_box_mode.get() == "auto":
            if not ligands:
                raise ValueError("No se encontró ningún ligando en el PDB para calcular la caja automáticamente. Usa el modo manual.")
            selected_lbl = self.var_selected_ligand.get()
            lig = next((l for l in ligands if l["label"] == selected_lbl), ligands[0])
            margin = float(self.var_box_margin.get() or 10.0)
            center = lig["center"]
            size = np.round(lig["span"] + margin, 1)
            self.var_cx.set(f"{center[0]:.3f}")
            self.var_cy.set(f"{center[1]:.3f}")
            self.var_cz.set(f"{center[2]:.3f}")
            self.var_sx.set(f"{size[0]:.1f}")
            self.var_sy.set(f"{size[1]:.1f}")
            self.var_sz.set(f"{size[2]:.1f}")

        chains_raw = self.var_chains.get().strip().upper()
        if chains_raw == "ALL" or chains_raw == "":
            selected_chains = set(chains)
        else:
            selected_chains = {c.strip() for c in chains_raw.split(",") if c.strip()}
            invalid = selected_chains - set(chains)
            if invalid:
                raise ValueError(f"Cadenas no encontradas en PDB: {invalid}. Disponibles: {chains}")

        conf_file = rec_dir / "conf.txt"
        save_conf_file(
            conf_file,
            self.var_cx.get(), self.var_cy.get(), self.var_cz.get(),
            self.var_sx.get(), self.var_sy.get(), self.var_sz.get(),
            self.var_exhaustiveness.get(), self.var_num_modes.get(), self.var_energy_range.get(),
        )

        charge_model = self.var_charge_model.get()
        cleaned_pdb = rec_dir / "receptor_cleaned.pdb"
        receptor_pdbqt = rec_dir / "receptor.pdbqt"

        structure = PDBParser(QUIET=True).get_structure("rec", str(original_pdb))
        io_pdb = PDBIO()
        io_pdb.set_structure(structure)
        io_pdb.save(str(cleaned_pdb), ChainReceptorSelector(selected_chains, keep_metals=True))

        audit = convert_cleaned_pdb_to_pdbqt(cleaned_pdb, receptor_pdbqt, charge_model=charge_model)

        info = {
            "original_pdb": original_pdb.name,
            "cleaned_pdb": cleaned_pdb.name,
            "receptor_pdbqt": receptor_pdbqt.name,
            "kept_chains": sorted(selected_chains),
            "box_mode": self.var_box_mode.get(),
            "charge_audit": audit,
            "center_x": self.var_cx.get(),
            "center_y": self.var_cy.get(),
            "center_z": self.var_cz.get(),
            "size_x": self.var_sx.get(),
            "size_y": self.var_sy.get(),
            "size_z": self.var_sz.get(),
            "exhaustiveness": self.var_exhaustiveness.get(),
            "num_modes": self.var_num_modes.get(),
            "energy_range": self.var_energy_range.get(),
        }
        (rec_dir / "receptor_info.json").write_text(json.dumps(info, indent=4), encoding="utf-8")

        self.log(
            f"[OK] Receptor preparado ({audit['charge_model']}) | Cadenas: {sorted(selected_chains)} | "
            f"Hidrógenos polares (HD): {audit['polar_hd_atoms']} | Carga neta: {audit['net_charge']:+.3f}"
        )
        self.log(f"[OK] Configuración guardada en: {conf_file}")

    def _run_external_script(self, script_name: str):
        import contextlib
        import importlib
        import io

        self.log(f"\n--- Ejecutando {script_name} ---")
        module_name = script_name.replace(".py", "")

        class GuiStream(io.TextIOBase):
            def __init__(self, log_fn):
                self.log_fn = log_fn
            def write(self, s):
                text = s.rstrip()
            
                if text:
                    self.log_fn(text)
                return len(s)

        stream = GuiStream(self.log)
        with contextlib.redirect_stdout(stream), contextlib.redirect_stderr(stream):
            if module_name in sys.modules:
                importlib.reload(sys.modules[module_name])
            else:
                importlib.import_module(module_name)
    # ==========================================================
    # BUTTON CALLBACKS
    # ==========================================================

    def on_run_prepare_ligands(self):
        def _worker():
            self._set_busy(True)
            try:
                proj_dir = self._ensure_project_dir()
                self._exec_prepare_ligands(proj_dir)
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error en Ligandos", str(e)))
            finally:
                self._set_busy(False)
        threading.Thread(target=_worker, daemon=True).start()

    def on_run_prepare_receptor(self):
        def _worker():
            self._set_busy(True)
            try:
                proj_dir = self._ensure_project_dir()
                self._exec_prepare_receptor(proj_dir)
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error en Receptor", str(e)))
            finally:
                self._set_busy(False)
        threading.Thread(target=_worker, daemon=True).start()

    def on_run_docking(self):
        def _worker():
            self._set_busy(True)
            try:
                self._ensure_project_dir()
                self._run_external_script("docking_screaning.py")
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error en Docking", str(e)))
            finally:
                self._set_busy(False)
        threading.Thread(target=_worker, daemon=True).start()

    def on_run_analysis(self):
        def _worker():
            self._set_busy(True)
            try:
                self._ensure_project_dir()
                self._run_external_script("docking_out.py")
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error en Análisis", str(e)))
            finally:
                self._set_busy(False)
        threading.Thread(target=_worker, daemon=True).start()

    def on_run_full_pipeline(self):
        def _worker():
            self._set_busy(True)
            try:
                proj_dir = self._ensure_project_dir()
                self._exec_prepare_ligands(proj_dir)
                self._exec_prepare_receptor(proj_dir)
                self._run_external_script("docking_screaning.py")
                self._run_external_script("docking_out.py")
                self.log("\n==========================================")
                self.log(" ¡PIPELINE COMPLETO FINALIZADO CON ÉXITO!")
                self.log("==========================================")
                self.after(0, lambda: messagebox.showinfo("Completado", "El cribado virtual y el análisis finalizaron correctamente."))
            except Exception as e:
                self.log(f"[ERROR] {e}")
                self.after(0, lambda: messagebox.showerror("Error en Pipeline", str(e)))
            finally:
                self._set_busy(False)
        threading.Thread(target=_worker, daemon=True).start()


if __name__ == "__main__":
    app = VinaScreeningGUI()
    app.mainloop()