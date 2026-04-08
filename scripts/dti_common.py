#!/usr/bin/env python3
"""
Utilidades compartidas para el cribado DTI de Apolo.

Centraliza:
- carga consistente de FASTA y bibliotecas de ligandos
- fingerprints Morgan
- embeddings ESM-2 con chunking para proteínas largas
- caching reproducible de features
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
LOG_DIR = BASE_DIR / "logs"
CACHE_DIR = DATA_DIR / "cache" / "dti"
RESULTS_DIR = DATA_DIR / "results"

DEFAULT_FASTA_DIR = DATA_DIR / "targets" / "fasta_massive"
DEFAULT_TARGET_SUMMARY_PATH = DATA_DIR / "targets" / "summary.csv"
DEFAULT_MODEL_PATH = DATA_DIR / "models" / "apolo_dti_xgboost_v3.json"
DEFAULT_METADATA_PATH = DATA_DIR / "models" / "apolo_model_metadata.json"

DEFAULT_PROBABILITY_THRESHOLD = 0.75
DEFAULT_TOP_PERCENT = 1.0
DEFAULT_MIN_SELECTED_PER_TARGET = 5
DEFAULT_CHUNK_RESIDUES = 1000
DEFAULT_CHUNK_OVERLAP = 200
DEFAULT_MORGAN_RADIUS = 2

ESM_EMBED_DIMS = {
    "facebook/esm2_t6_8M_UR50D": 320,
    "facebook/esm2_t12_35M_UR50D": 480,
    "facebook/esm2_t30_150M_UR50D": 640,
    "facebook/esm2_t33_650M_UR50D": 1280,
    "facebook/esm2_t36_3B_UR50D": 2560,
    "facebook/esm2_t48_15B_UR50D": 5120,
}


@dataclass
class ModelMetadata:
    model_type: str
    esm_version: str
    features_dim: int
    threshold_nM: int
    metrics: Dict[str, float]
    raw: Dict[str, object]


@dataclass
class TargetRecord:
    target_id: str
    target_label: str
    sequence: str
    fasta_path: str
    sequence_length: int


@dataclass
class LigandLibrary:
    dataframe: pd.DataFrame
    smiles_column: str
    ligand_name_column: str
    ligand_id_column: str


def setup_logger(name: str, prefix: str, run_id: str, verbose: bool = False) -> logging.Logger:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)
    if logger.handlers:
        return logger

    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    file_handler = logging.FileHandler(LOG_DIR / f"{prefix}_{run_id}.log", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    return logger


def load_model_metadata(metadata_path: Path) -> ModelMetadata:
    with open(metadata_path, "r", encoding="utf-8") as handle:
        payload = json.load(handle)

    return ModelMetadata(
        model_type=str(payload.get("model_type", "")),
        esm_version=str(payload.get("esm_version", "")),
        features_dim=int(payload.get("features_dim", 0)),
        threshold_nM=int(payload.get("threshold_nM", 1000)),
        metrics=dict(payload.get("metrics", {})),
        raw=payload,
    )


def infer_esm_embedding_dim(esm_version: str) -> int:
    if esm_version in ESM_EMBED_DIMS:
        return ESM_EMBED_DIMS[esm_version]
    raise ValueError(f"Dimensión desconocida para el modelo ESM: {esm_version}")


def infer_fingerprint_bits(metadata: ModelMetadata) -> int:
    esm_dim = infer_esm_embedding_dim(metadata.esm_version)
    bits = metadata.features_dim - esm_dim
    if bits <= 0:
        raise ValueError(
            f"features_dim={metadata.features_dim} no es compatible con esm_dim={esm_dim}"
        )
    return bits


def sanitize_identifier(text: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in str(text).strip())
    while "__" in cleaned:
        cleaned = cleaned.replace("__", "_")
    return cleaned.strip("._") or "item"


def hash_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def hash_targets(targets: Sequence[TargetRecord]) -> str:
    payload = "|".join(f"{item.target_id}:{item.sequence}" for item in targets)
    return hash_text(payload)


def hash_ligands(df: pd.DataFrame, ligand_id_col: str, smiles_col: str) -> str:
    parts = []
    for _, row in df.iterrows():
        parts.append(f"{row[ligand_id_col]}:{row[smiles_col]}")
    return hash_text("|".join(parts))


def choose_latest_ligand_library() -> Path:
    versioned = sorted((DATA_DIR / "ligands").glob("v*/ligand_library.csv"))
    if versioned:
        return versioned[-1]

    repository = DATA_DIR / "ligands" / "repository" / "ligand_library.csv"
    if repository.exists():
        return repository

    legacy = DATA_DIR / "ligands" / "andean_library.csv"
    if legacy.exists():
        return legacy

    raise FileNotFoundError("No se encontró una biblioteca de ligandos compatible")


def load_targets_from_fasta(fasta_dir: Path) -> List[TargetRecord]:
    targets: List[TargetRecord] = []
    for fasta_path in sorted(fasta_dir.glob("*.fasta")):
        sequence = read_fasta_sequence(fasta_path)
        stem = fasta_path.stem
        if "_" in stem:
            target_id, target_label = stem.split("_", 1)
        else:
            target_id, target_label = stem, stem
        targets.append(
            TargetRecord(
                target_id=target_id,
                target_label=target_label,
                sequence=sequence,
                fasta_path=str(fasta_path),
                sequence_length=len(sequence),
            )
        )
    return targets


def read_fasta_sequence(fasta_path: Path) -> str:
    with open(fasta_path, "r", encoding="utf-8") as handle:
        lines = [line.strip() for line in handle if line.strip()]
    return "".join(line for line in lines if not line.startswith(">"))


def load_ligand_library(csv_path: Path) -> LigandLibrary:
    df = pd.read_csv(csv_path)

    smiles_column = pick_first_existing(
        df.columns,
        ("identity_smiles", "isomeric_smiles", "canonical_smiles", "SMILES", "smiles"),
    )
    name_column = pick_first_existing(
        df.columns,
        ("resolved_label", "original_name", "query", "name", "compound_name"),
    )
    ligand_id_column = pick_first_existing(
        df.columns,
        ("pubchem_cid", "cid", "inchikey", "source_record_id", "resolved_label", "original_name"),
    )

    if smiles_column is None or name_column is None or ligand_id_column is None:
        raise ValueError(f"CSV de ligandos incompatible: {csv_path}")

    df = df.copy()
    df[smiles_column] = df[smiles_column].fillna("").astype(str).str.strip()
    df = df[df[smiles_column] != ""].reset_index(drop=True)

    if ligand_id_column not in df.columns:
        df[ligand_id_column] = df[name_column]
    df[ligand_id_column] = df[ligand_id_column].fillna(df[name_column]).astype(str)
    df[name_column] = df[name_column].fillna(df[ligand_id_column]).astype(str)

    return LigandLibrary(
        dataframe=df,
        smiles_column=smiles_column,
        ligand_name_column=name_column,
        ligand_id_column=ligand_id_column,
    )


def pick_first_existing(columns: Iterable[str], candidates: Sequence[str]) -> Optional[str]:
    existing = set(columns)
    for candidate in candidates:
        if candidate in existing:
            return candidate
    return None


def get_morgan_fingerprints(
    library: LigandLibrary,
    bits: int,
    cache_key: str,
    logger: logging.Logger,
    radius: int = DEFAULT_MORGAN_RADIUS,
) -> np.ndarray:
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE_DIR / f"ligands_{cache_key}_r{radius}_b{bits}.npz"
    if cache_path.exists():
        logger.info(f"Cargando fingerprints desde cache: {cache_path.name}")
        payload = np.load(cache_path, allow_pickle=True)
        return payload["fingerprints"].astype(np.float32)

    logger.info(f"Generando fingerprints Morgan para {len(library.dataframe)} ligandos")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits)
    fingerprints = []

    for smiles in library.dataframe[library.smiles_column].tolist():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            fingerprints.append(np.zeros(bits, dtype=np.float32))
            continue
        fp = generator.GetFingerprint(mol)
        arr = np.zeros(bits, dtype=np.float32)
        bit_indices = list(fp.GetOnBits())
        if bit_indices:
            arr[bit_indices] = 1.0
        fingerprints.append(arr)

    fp_matrix = np.asarray(fingerprints, dtype=np.float32)
    np.savez_compressed(cache_path, fingerprints=fp_matrix)
    logger.info(f"Fingerprints cacheados: {cache_path.name}")
    return fp_matrix


class ESMEmbedder:
    def __init__(
        self,
        model_name_or_path: str,
        embed_dim: int,
        logger: logging.Logger,
        device: str = "auto",
        chunk_residues: int = DEFAULT_CHUNK_RESIDUES,
        chunk_overlap: int = DEFAULT_CHUNK_OVERLAP,
    ):
        self.model_name_or_path = model_name_or_path
        self.logger = logger
        self.device_mode = device
        self.chunk_residues = chunk_residues
        self.chunk_overlap = chunk_overlap
        self._model = None
        self._tokenizer = None
        self._torch = None
        self._device = None
        self._embed_dim = embed_dim

    @property
    def embed_dim(self) -> int:
        return self._embed_dim

    def load(self) -> None:
        if self._model is not None and self._tokenizer is not None:
            return

        import torch
        from transformers import AutoModel, AutoTokenizer

        if self.device_mode == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        else:
            device = self.device_mode

        self.logger.info(f"Cargando {self.model_name_or_path} en {device}")
        self._torch = torch
        self._device = torch.device(device)
        try:
            self._tokenizer = AutoTokenizer.from_pretrained(self.model_name_or_path)
            self._model = AutoModel.from_pretrained(self.model_name_or_path).to(self._device)
        except OSError as exc:
            raise RuntimeError(
                "No se pudo cargar el modelo ESM-2 650M. "
                "Si ya lo descargaste en otra máquina o en Colab, apunta al directorio local con "
                "`--esm-model-path`. Si no existe localmente, este entorno necesita acceso a Hugging Face."
            ) from exc
        self._model.eval()

    def embed_sequence(self, sequence: str) -> np.ndarray:
        sequence = (sequence or "").strip()
        if not sequence:
            return np.zeros(self.embed_dim, dtype=np.float32)

        self.load()
        chunks = list(build_sequence_chunks(sequence, self.chunk_residues, self.chunk_overlap))
        if not chunks:
            return np.zeros(self.embed_dim, dtype=np.float32)

        chunk_embeddings = []
        weights = []
        for chunk in chunks:
            chunk_embeddings.append(self._embed_chunk(chunk))
            weights.append(len(chunk))

        stacked = np.vstack(chunk_embeddings)
        weight_array = np.asarray(weights, dtype=np.float32)
        normalized = weight_array / max(weight_array.sum(), 1.0)
        return np.average(stacked, axis=0, weights=normalized).astype(np.float32)

    def _embed_chunk(self, chunk: str) -> np.ndarray:
        inputs = self._tokenizer(
            chunk,
            return_tensors="pt",
            truncation=True,
            max_length=min(len(chunk) + 2, 1022),
        )
        inputs = {key: value.to(self._device) for key, value in inputs.items()}

        with self._torch.no_grad():
            outputs = self._model(**inputs)

        hidden = outputs.last_hidden_state
        mask = inputs["attention_mask"].unsqueeze(-1).expand(hidden.size()).float()
        summed = self._torch.sum(hidden * mask, dim=1)
        denom = self._torch.clamp(mask.sum(dim=1), min=1e-9)
        embedding = (summed / denom).squeeze(0).detach().cpu().numpy().astype(np.float32)

        del inputs, outputs, hidden, mask, summed, denom
        if self._device.type == "cuda":
            self._torch.cuda.empty_cache()
        return embedding


def build_sequence_chunks(sequence: str, chunk_size: int, overlap: int) -> Iterable[str]:
    if len(sequence) <= chunk_size:
        yield sequence
        return

    step = max(1, chunk_size - overlap)
    start = 0
    while start < len(sequence):
        end = min(len(sequence), start + chunk_size)
        yield sequence[start:end]
        if end >= len(sequence):
            break
        start += step


def get_target_embeddings(
    targets: Sequence[TargetRecord],
    metadata: ModelMetadata,
    logger: logging.Logger,
    cache_key: str,
    esm_model_path: Optional[str] = None,
    device: str = "auto",
    chunk_residues: int = DEFAULT_CHUNK_RESIDUES,
    chunk_overlap: int = DEFAULT_CHUNK_OVERLAP,
) -> Dict[str, np.ndarray]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    model_tag = sanitize_identifier(metadata.esm_version.split("/")[-1])
    cache_path = CACHE_DIR / f"targets_{cache_key}_{model_tag}.npz"

    if cache_path.exists():
        logger.info(f"Cargando embeddings de targets desde cache: {cache_path.name}")
        payload = np.load(cache_path, allow_pickle=True)
        target_ids = payload["target_ids"].tolist()
        embeddings = payload["embeddings"].astype(np.float32)
        return {target_id: embeddings[idx] for idx, target_id in enumerate(target_ids)}

    embedder = ESMEmbedder(
        model_name_or_path=esm_model_path or metadata.esm_version,
        embed_dim=infer_esm_embedding_dim(metadata.esm_version),
        logger=logger,
        device=device,
        chunk_residues=chunk_residues,
        chunk_overlap=chunk_overlap,
    )

    embeddings: Dict[str, np.ndarray] = {}
    logger.info(f"Generando embeddings para {len(targets)} targets")
    for target in targets:
        embeddings[target.target_id] = embedder.embed_sequence(target.sequence)

    ordered_ids = [item.target_id for item in targets]
    matrix = np.vstack([embeddings[target_id] for target_id in ordered_ids]).astype(np.float32)
    np.savez_compressed(cache_path, target_ids=np.asarray(ordered_ids, dtype=object), embeddings=matrix)
    logger.info(f"Embeddings cacheados: {cache_path.name}")
    return embeddings


def now_run_id() -> str:
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def write_json(path: Path, payload: Dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
