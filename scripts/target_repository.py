#!/usr/bin/env python3
"""
Repositorio robusto de targets proteicos para Apolo.

Características clave:
- Carga panel científico desde YAML, no hardcodeado en código.
- Versionado reproducible por fecha en data/targets/raw/YYYYMMDD/.
- Descarga secuencias con prioridad UniProt Swiss-Prot y fallback NCBI.
- Descarga estructuras experimentales desde RCSB y AlphaFold como fallback.
- Limpieza y separación explícita de receptor vs ligando co-cristalizado.
- Metadatos completos, checksums SHA256 y resumen CSV consolidado.
- Procesamiento concurrente para escalar a docenas de targets.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import requests
import yaml
from Bio import Entrez, SeqIO
from Bio.PDB import PDBParser

try:
    from rdkit import Chem
except ModuleNotFoundError:
    Chem = None


BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "targets"
REPOSITORY_DIR = DATA_DIR / "repository"
SUMMARY_CSV = DATA_DIR / "summary.csv"
REPOSITORY_SUMMARY_CSV = REPOSITORY_DIR / "targets_summary.csv"
CACHE_DIR = REPOSITORY_DIR / "cache"
INDEX_JSON = CACHE_DIR / "target_index.json"
LOG_DIR = BASE_DIR / "logs"

DEFAULT_PANEL_PATH = BASE_DIR / "config" / "targets_panel.yaml"
DEFAULT_DELAY = 0.2
DEFAULT_TIMEOUT = 30
DEFAULT_MAX_RETRIES = 4
DEFAULT_MIN_SEQUENCE_LENGTH = 50
DEFAULT_MAX_X_RATIO = 0.05
DEFAULT_MAX_WORKERS = 4
DEFAULT_POCKET_PADDING = 4.0
DEFAULT_POCKET_THRESHOLD = 300.0
DEFAULT_USER_AGENT = "ApoloTargetRepository/2.0 (contact: apolo@bioinformatics.local)"

UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY_METADATA_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
ALPHAFOLD_URLS = [
    "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v4.pdb",
    "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v3.pdb",
    "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v2.pdb",
]

UNIPROT_ACCESSION_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9])(?:-\d+)?$",
    re.IGNORECASE,
)
PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
STANDARD_AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL", "MSE",
}
WATER_NAMES = {"HOH", "WAT", "H2O"}
COMMON_IONS = {
    "NA", "CL", "MG", "CA", "ZN", "FE", "MN", "K", "CU", "CO", "NI", "CD",
    "HG", "SO4", "PO4",
}
COMMON_COFACTORS = {
    "HEM", "NAD", "NAP", "FAD", "FMN", "SAM", "SAH", "COA", "PLP", "GDP",
    "GTP", "ATP", "ADP", "AMP", "NAG",
}


@dataclass
class TargetSpec:
    query: str
    label: str = ""
    uniprot_id: str = ""
    ncbi_id: str = ""
    gene: str = ""
    organism: str = ""
    disease: str = ""
    target_type: str = ""
    preferred_structure: str = ""
    structure_source: str = ""
    preferred_chain: str = ""
    last_updated: str = ""
    therapeutic_relevance: str = ""
    reviewed_required: bool = True
    evidence_required: bool = True
    notes: str = ""


@dataclass
class SequenceRecord:
    accession: str
    source: str
    fasta_text: str
    sequence: str
    description: str = ""
    organism: str = ""
    reviewed: str = ""
    evidence: str = ""
    sequence_version: str = ""
    source_url: str = ""


@dataclass
class StructureRecord:
    structure_id: str
    source: str
    pdb_text: str
    source_url: str = ""
    model_version: str = ""


@dataclass
class RunLayout:
    run_id: str
    raw_root: Path
    clean_root: Path
    metadata_root: Path
    fasta_dir: Path
    structures_original_dir: Path
    structures_clean_dir: Path
    structures_receptor_dir: Path
    structures_ligand_dir: Path
    pdbqt_receptor_dir: Path
    pdbqt_ligand_dir: Path
    pocket_dir: Path


@dataclass
class PreparedStructure:
    receptor_pdb_path: Path
    ligand_pdb_path: Optional[Path]
    clean_structure_path: Path
    receptor_pdbqt_path: Optional[Path]
    ligand_pdbqt_path: Optional[Path]
    pocket_center: Optional[Tuple[float, float, float]]
    pocket_volume: Optional[float]
    pocket_method: str
    chain_rmsd: Optional[float]
    cofactors_kept: List[str] = field(default_factory=list)
    chain_ids: List[str] = field(default_factory=list)
    removed_waters: int = 0
    removed_ions: int = 0
    removed_other_hets: int = 0


class RateLimiter:
    """Rate limiter simple por bucket/API."""

    def __init__(self, delay_seconds: float):
        self.delay_seconds = max(0.0, delay_seconds)
        self._last_call: Dict[str, float] = {}
        self._lock = threading.Lock()

    def wait(self, bucket: str) -> None:
        with self._lock:
            last = self._last_call.get(bucket)
            now = time.time()
            elapsed = 0.0 if last is None else now - last
            if elapsed < self.delay_seconds:
                time.sleep(self.delay_seconds - elapsed)
            self._last_call[bucket] = time.time()


class TargetRepository:
    def __init__(
        self,
        logger: logging.Logger,
        layout: RunLayout,
        email: str,
        delay_seconds: float = DEFAULT_DELAY,
        timeout: int = DEFAULT_TIMEOUT,
        max_retries: int = DEFAULT_MAX_RETRIES,
        min_sequence_length: int = DEFAULT_MIN_SEQUENCE_LENGTH,
        max_x_ratio: float = DEFAULT_MAX_X_RATIO,
        pocket_padding: float = DEFAULT_POCKET_PADDING,
        pocket_volume_threshold: float = DEFAULT_POCKET_THRESHOLD,
        max_workers: int = DEFAULT_MAX_WORKERS,
    ):
        self.logger = logger
        self.layout = layout
        self.delay_seconds = delay_seconds
        self.timeout = timeout
        self.max_retries = max_retries
        self.min_sequence_length = min_sequence_length
        self.max_x_ratio = max_x_ratio
        self.pocket_padding = pocket_padding
        self.pocket_volume_threshold = pocket_volume_threshold
        self.max_workers = max_workers
        self.rate_limiter = RateLimiter(delay_seconds)
        self._session_local = threading.local()
        self._disable_env_proxy = False
        Entrez.email = email
        self.index = self._load_index()
        self.index_lock = threading.Lock()

    def _get_session(self, trust_env: bool = True) -> requests.Session:
        attr_name = "session_env" if trust_env else "session_noenv"
        session = getattr(self._session_local, attr_name, None)
        if session is None:
            session = requests.Session()
            session.headers.update({"User-Agent": DEFAULT_USER_AGENT})
            session.trust_env = trust_env
            setattr(self._session_local, attr_name, session)
        return session

    def _load_index(self) -> Dict[str, Dict[str, str]]:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        if INDEX_JSON.exists():
            try:
                with open(INDEX_JSON, "r", encoding="utf-8") as handle:
                    data = json.load(handle)
                if isinstance(data, dict):
                    data.setdefault("sequence_hash", {})
                    data.setdefault("structure_hash", {})
                    return data
            except Exception as exc:
                self.logger.warning(f"No se pudo leer target_index.json: {exc}")
        return {"sequence_hash": {}, "structure_hash": {}}

    def _save_index(self) -> None:
        with self.index_lock:
            with open(INDEX_JSON, "w", encoding="utf-8") as handle:
                json.dump(self.index, handle, indent=2, ensure_ascii=False)

    def process_targets(self, specs: Sequence[TargetSpec]) -> List[Dict[str, str]]:
        results: List[Dict[str, str]] = []
        future_map = {}
        total = len(specs)
        self.logger.info(f"Procesando {total} targets con max_workers={self.max_workers}")

        with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
            for index, spec in enumerate(specs, start=1):
                future = executor.submit(self.process_single_target, spec, index, total)
                future_map[future] = spec

            for future in as_completed(future_map):
                spec = future_map[future]
                try:
                    results.append(future.result())
                except Exception as exc:
                    self.logger.exception(f"Fallo inesperado procesando {spec.label or spec.query}: {exc}")
                    results.append(self._error_row(spec, str(exc)))

        results.sort(key=lambda row: row["request_id"])
        self._save_index()
        self._write_summary(results)
        return results

    def process_single_target(self, spec: TargetSpec, index: int, total: int) -> Dict[str, str]:
        label = spec.label or spec.query
        self.logger.info("=" * 80)
        self.logger.info(f"[{index}/{total}] Procesando target: {label}")
        self.logger.info("=" * 80)

        row = self._empty_summary_row(spec)
        row["status"] = "partial"

        sequence_record = self.resolve_sequence(spec)
        if sequence_record:
            if self.validate_sequence(sequence_record.sequence):
                seq_artifacts = self.persist_sequence(sequence_record, spec)
                row.update(seq_artifacts)
            else:
                row["sequence_status"] = "invalid"
                row["message"] = append_message(row["message"], "Secuencia no pasó validación")
        else:
            row["sequence_status"] = "missing"
            row["message"] = append_message(row["message"], "Secuencia no encontrada")

        structure_record = self.resolve_structure(spec, sequence_record)
        if structure_record:
            struct_artifacts = self.persist_structure(structure_record, spec)
            row.update(struct_artifacts)
            prepared = self.prepare_structure_assets(structure_record, spec, struct_artifacts["raw_structure_path"])
            row.update(self.structure_metrics_to_row(prepared))
        else:
            row["structure_status"] = "missing"
            row["message"] = append_message(row["message"], "Estructura no encontrada")

        row["status"] = self.final_status(row)
        self.write_metadata(spec, row)
        return row

    def resolve_sequence(self, spec: TargetSpec) -> Optional[SequenceRecord]:
        accession_candidates = []
        if spec.uniprot_id:
            accession_candidates.append(spec.uniprot_id)
        if looks_like_uniprot_accession(spec.query):
            accession_candidates.append(spec.query)

        for accession in unique_values(accession_candidates):
            record = self.fetch_uniprot_record(accession)
            if record:
                return record

        uniprot_query = build_uniprot_query(spec)
        if uniprot_query:
            hit = self.search_uniprot_accession(uniprot_query)
            if hit:
                record = self.fetch_uniprot_record(hit)
                if record:
                    return record

        if spec.ncbi_id:
            record = self.fetch_ncbi_fasta(spec.ncbi_id)
            if record:
                return record

        ncbi_query = build_ncbi_query(spec)
        if ncbi_query:
            hit = self.search_ncbi_protein(ncbi_query)
            if hit:
                return self.fetch_ncbi_fasta(hit)
        return None

    def resolve_structure(
        self,
        spec: TargetSpec,
        sequence_record: Optional[SequenceRecord],
    ) -> Optional[StructureRecord]:
        preferred = (spec.preferred_structure or "").strip()
        source_hint = (spec.structure_source or "").strip().lower()

        if preferred and preferred.lower() == "alphafold":
            accession = sequence_record.accession if sequence_record else spec.uniprot_id
            if accession:
                record = self.fetch_alphafold_structure(accession)
                if record:
                    return record
            rcsb_hit = self.search_best_rcsb_structure(spec, sequence_record)
            if rcsb_hit:
                record = self.fetch_rcsb_structure(rcsb_hit)
                if record:
                    return record

        if preferred and looks_like_pdb_id(preferred):
            record = self.fetch_rcsb_structure(preferred)
            if record:
                return record

        if looks_like_pdb_id(spec.query):
            record = self.fetch_rcsb_structure(spec.query)
            if record:
                return record

        if source_hint == "alphafold":
            accession = sequence_record.accession if sequence_record else spec.uniprot_id
            if accession:
                record = self.fetch_alphafold_structure(accession)
                if record:
                    return record
            rcsb_hit = self.search_best_rcsb_structure(spec, sequence_record)
            if rcsb_hit:
                record = self.fetch_rcsb_structure(rcsb_hit)
                if record:
                    return record

        if preferred and not looks_like_pdb_id(preferred):
            accession = sequence_record.accession if sequence_record else spec.uniprot_id
            if accession:
                record = self.fetch_alphafold_structure(accession)
                if record:
                    return record
            rcsb_hit = self.search_best_rcsb_structure(spec, sequence_record)
            if rcsb_hit:
                record = self.fetch_rcsb_structure(rcsb_hit)
                if record:
                    return record

        rcsb_hit = self.search_best_rcsb_structure(spec, sequence_record)
        if rcsb_hit:
            record = self.fetch_rcsb_structure(rcsb_hit)
            if record:
                return record

        if sequence_record:
            return self.fetch_alphafold_structure(sequence_record.accession)
        if spec.uniprot_id:
            return self.fetch_alphafold_structure(spec.uniprot_id)
        return None

    def search_best_rcsb_structure(
        self,
        spec: TargetSpec,
        sequence_record: Optional[SequenceRecord],
    ) -> Optional[str]:
        candidates: List[Dict[str, object]] = []
        queries = build_rcsb_search_queries(spec, sequence_record)

        seen_ids = set()
        for query_payload in queries:
            response = self._http_post(RCSB_SEARCH_URL, "rcsb", expected_statuses=(200,), json=query_payload)
            if not response or response.status_code != 200:
                continue
            try:
                payload = response.json()
            except Exception:
                continue

            for result in payload.get("result_set", []):
                pdb_id = result if isinstance(result, str) else result.get("identifier", "")
                if not pdb_id:
                    continue
                pdb_id = pdb_id.upper()
                if pdb_id in seen_ids:
                    continue
                seen_ids.add(pdb_id)
                metadata = self.fetch_rcsb_entry_metadata(pdb_id)
                if not metadata:
                    continue
                candidates.append(self.score_rcsb_candidate(pdb_id, metadata))

            if candidates:
                break

        if not candidates:
            return None

        candidates.sort(key=lambda item: item["sort_key"])
        best = candidates[0]
        self.logger.info(f"RCSB search resolvio {spec.label or spec.query} -> {best['pdb_id']}")
        return str(best["pdb_id"])

    def fetch_rcsb_entry_metadata(self, pdb_id: str) -> Optional[Dict]:
        response = self._http_get(
            RCSB_ENTRY_METADATA_URL.format(pdb_id=pdb_id.upper()),
            "rcsb",
            expected_statuses=(200, 404),
        )
        if not response or response.status_code != 200:
            return None
        try:
            return response.json()
        except Exception:
            return None

    def score_rcsb_candidate(self, pdb_id: str, metadata: Dict) -> Dict[str, object]:
        entry_info = metadata.get("rcsb_entry_info", {}) or {}
        resolutions = entry_info.get("resolution_combined") or []
        resolution = float(resolutions[0]) if resolutions else 99.0
        nonpolymer_count = int(entry_info.get("nonpolymer_entity_count") or 0)
        has_ligand = nonpolymer_count > 0
        good_resolution = resolution <= 2.5
        sort_key = (
            0 if good_resolution else 1,
            0 if has_ligand else 1,
            resolution,
            pdb_id,
        )
        return {
            "pdb_id": pdb_id,
            "resolution": resolution,
            "has_ligand": has_ligand,
            "sort_key": sort_key,
        }

    def fetch_uniprot_record(self, accession: str) -> Optional[SequenceRecord]:
        accession = accession.strip()
        metadata = self.fetch_uniprot_metadata(accession)
        if metadata is None:
            return None

        response = self._http_get(UNIPROT_FASTA_URL.format(accession=accession), "uniprot", expected_statuses=(200, 404))
        if not response or response.status_code != 200:
            return None

        records = list(SeqIO.parse(io.StringIO(response.text), "fasta"))
        if not records:
            return None

        record = records[0]
        sequence = str(record.seq).strip()
        reviewed = "reviewed" if metadata.get("entryType", "").lower().startswith("uniprotkb reviewed") else "unreviewed"
        evidence = extract_uniprot_evidence(metadata)
        source_url = UNIPROT_ENTRY_URL.format(accession=accession)
        return SequenceRecord(
            accession=accession,
            source="UniProt",
            fasta_text=response.text.strip() + "\n",
            sequence=sequence,
            description=record.description,
            organism=extract_uniprot_organism(metadata),
            reviewed=reviewed,
            evidence=evidence,
            sequence_version=str(metadata.get("entryVersion", "")),
            source_url=source_url,
        )

    def fetch_uniprot_metadata(self, accession: str) -> Optional[Dict]:
        response = self._http_get(UNIPROT_ENTRY_URL.format(accession=accession), "uniprot", expected_statuses=(200, 404))
        if not response or response.status_code != 200:
            return None
        try:
            return response.json()
        except Exception:
            return None

    def search_uniprot_accession(self, query: str) -> Optional[str]:
        params = {
            "query": query,
            "fields": "accession,protein_name,organism_name,reviewed,length",
            "format": "tsv",
            "size": 5,
        }
        response = self._http_get(UNIPROT_SEARCH_URL, "uniprot", expected_statuses=(200,), params=params)
        if not response or response.status_code != 200:
            return None

        lines = [line.strip() for line in response.text.splitlines() if line.strip()]
        if len(lines) < 2:
            return None

        for line in lines[1:]:
            parts = line.split("\t")
            if parts and parts[0]:
                return parts[0]
        return None

    def search_ncbi_protein(self, query: str) -> Optional[str]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait("ncbi")
            try:
                handle = Entrez.esearch(db="protein", term=query, retmax=1, sort="relevance")
                result = Entrez.read(handle)
                handle.close()
                ids = result.get("IdList", [])
                if ids:
                    return ids[0]
                return None
            except Exception as exc:
                self.logger.warning(f"ncbi search intento {attempt}/{self.max_retries} fallo: {exc}")
                if attempt < self.max_retries:
                    time.sleep(backoff_seconds(attempt, self.delay_seconds))
        return None

    def fetch_ncbi_fasta(self, accession_or_id: str) -> Optional[SequenceRecord]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait("ncbi")
            try:
                handle = Entrez.efetch(db="protein", id=accession_or_id, rettype="fasta", retmode="text")
                records = list(SeqIO.parse(handle, "fasta"))
                handle.close()
                if not records:
                    return None
                record = records[0]
                sequence = str(record.seq).strip()
                return SequenceRecord(
                    accession=record.id,
                    source="NCBI",
                    fasta_text=record.format("fasta"),
                    sequence=sequence,
                    description=record.description,
                    reviewed="unknown",
                    evidence="ncbi_protein",
                    source_url=f"https://www.ncbi.nlm.nih.gov/protein/{record.id}",
                )
            except Exception as exc:
                self.logger.warning(f"ncbi fetch intento {attempt}/{self.max_retries} fallo: {exc}")
                if attempt < self.max_retries:
                    time.sleep(backoff_seconds(attempt, self.delay_seconds))
        return None

    def fetch_rcsb_structure(self, pdb_id: str) -> Optional[StructureRecord]:
        pdb_id = pdb_id.upper()
        response = self._http_get(RCSB_PDB_URL.format(pdb_id=pdb_id), "rcsb", expected_statuses=(200, 404))
        if not response or response.status_code != 200:
            return None
        text = response.text
        if "ATOM" not in text and "HETATM" not in text:
            return None
        return StructureRecord(
            structure_id=pdb_id,
            source="RCSB",
            pdb_text=text.strip() + "\n",
            source_url=f"https://www.rcsb.org/structure/{pdb_id}",
            model_version="experimental",
        )

    def fetch_alphafold_structure(self, accession: str) -> Optional[StructureRecord]:
        accession = accession.split("-")[0].upper()
        for template in ALPHAFOLD_URLS:
            url = template.format(accession=accession)
            response = self._http_get(url, "alphafold", expected_statuses=(200, 404))
            if response and response.status_code == 200:
                text = response.text
                if "ATOM" in text or "HETATM" in text:
                    return StructureRecord(
                        structure_id=f"AF-{accession}",
                        source="AlphaFold",
                        pdb_text=text.strip() + "\n",
                        source_url=url,
                        model_version=url.split("-")[-1].replace(".pdb", ""),
                    )
        return None

    def validate_sequence(self, sequence: str) -> bool:
        if len(sequence) < self.min_sequence_length:
            return False
        x_ratio = sequence.upper().count("X") / max(len(sequence), 1)
        if x_ratio > self.max_x_ratio:
            return False
        return True

    def persist_sequence(self, record: SequenceRecord, spec: TargetSpec) -> Dict[str, str]:
        sequence_hash = sha256_text(record.sequence)
        fasta_name = sanitize_filename(record.accession or spec.label or spec.query) + ".fasta"
        fasta_path = self.layout.fasta_dir / fasta_name
        write_text_file(fasta_path, record.fasta_text)

        duplicate_of = ""
        with self.index_lock:
            existing = self.index["sequence_hash"].get(sequence_hash)
            if existing and Path(existing).exists() and Path(existing) != fasta_path:
                duplicate_of = existing
            else:
                self.index["sequence_hash"][sequence_hash] = str(fasta_path)

        return {
            "sequence_status": "downloaded",
            "sequence_source": record.source,
            "sequence_accession": record.accession,
            "sequence_length": str(len(record.sequence)),
            "sequence_hash": sequence_hash,
            "sequence_reviewed": record.reviewed,
            "sequence_evidence": record.evidence,
            "fasta_path": str(fasta_path),
            "sequence_duplicate_of": duplicate_of,
            "sequence_source_url": record.source_url,
        }

    def persist_structure(self, record: StructureRecord, spec: TargetSpec) -> Dict[str, str]:
        structure_hash = sha256_text(record.pdb_text)
        struct_name = sanitize_filename(record.structure_id or spec.label or spec.query) + ".pdb"
        raw_path = self.layout.structures_original_dir / struct_name
        write_text_file(raw_path, record.pdb_text)

        duplicate_of = ""
        with self.index_lock:
            existing = self.index["structure_hash"].get(structure_hash)
            if existing and Path(existing).exists() and Path(existing) != raw_path:
                duplicate_of = existing
            else:
                self.index["structure_hash"][structure_hash] = str(raw_path)

        return {
            "structure_status": "downloaded",
            "structure_source": record.source,
            "structure_id": record.structure_id,
            "structure_hash": structure_hash,
            "raw_structure_path": str(raw_path),
            "structure_duplicate_of": duplicate_of,
            "structure_source_url": record.source_url,
            "structure_model_version": record.model_version,
        }

    def prepare_structure_assets(
        self,
        record: StructureRecord,
        spec: TargetSpec,
        raw_structure_path: str,
    ) -> PreparedStructure:
        raw_path = Path(raw_structure_path)
        clean_path = self.layout.structures_clean_dir / raw_path.name
        receptor_path = self.layout.structures_receptor_dir / raw_path.name.replace(".pdb", "_receptor.pdb")
        ligand_path = self.layout.structures_ligand_dir / raw_path.name.replace(".pdb", "_ligand.pdb")
        receptor_pdbqt_path = self.layout.pdbqt_receptor_dir / raw_path.name.replace(".pdb", "_receptor.pdbqt")
        ligand_pdbqt_path = self.layout.pdbqt_ligand_dir / raw_path.name.replace(".pdb", "_ligand.pdbqt")

        lines = read_text_lines(raw_path)
        receptor_lines, ligand_lines, clean_lines, stats, chain_ids, cofactors_kept = split_pdb_content(lines)

        write_text_file(clean_path, "".join(clean_lines))
        write_text_file(receptor_path, "".join(receptor_lines))

        ligand_real_path: Optional[Path] = None
        if ligand_lines:
            write_text_file(ligand_path, "".join(ligand_lines))
            ligand_real_path = ligand_path

        receptor_pdbqt_real = self.try_prepare_pdbqt(receptor_path, receptor_pdbqt_path, kind="receptor")
        ligand_pdbqt_real = None
        if ligand_real_path:
            ligand_pdbqt_real = self.try_prepare_pdbqt(ligand_real_path, ligand_pdbqt_path, kind="ligand")

        pocket_center = None
        pocket_volume = None
        pocket_method = "unavailable"

        if ligand_real_path:
            coords = extract_atom_coordinates(ligand_real_path)
            if coords:
                pocket_center = calculate_centroid(coords)
                pocket_volume = estimate_pocket_volume(coords, padding=self.pocket_padding)
                pocket_method = "cocrystal_ligand_bbox"
                pocket_payload = {
                    "center_x": pocket_center[0],
                    "center_y": pocket_center[1],
                    "center_z": pocket_center[2],
                    "estimated_volume_a3": pocket_volume,
                    "method": pocket_method,
                    "druggable": pocket_volume >= self.pocket_volume_threshold,
                }
                pocket_file = self.layout.pocket_dir / raw_path.name.replace(".pdb", "_pocket.json")
                write_json_file(pocket_file, pocket_payload)

        chain_rmsd = calculate_chain_centroid_rmsd(receptor_path)
        return PreparedStructure(
            receptor_pdb_path=receptor_path,
            ligand_pdb_path=ligand_real_path,
            clean_structure_path=clean_path,
            receptor_pdbqt_path=receptor_pdbqt_real,
            ligand_pdbqt_path=ligand_pdbqt_real,
            pocket_center=pocket_center,
            pocket_volume=pocket_volume,
            pocket_method=pocket_method,
            chain_rmsd=chain_rmsd,
            cofactors_kept=cofactors_kept,
            chain_ids=chain_ids,
            removed_waters=stats["waters"],
            removed_ions=stats["ions"],
            removed_other_hets=stats["other_hets"],
        )

    def try_prepare_pdbqt(self, input_path: Path, output_path: Path, kind: str) -> Optional[Path]:
        commands, temp_input_path = self._build_pdbqt_commands(input_path, output_path, kind)
        try:
            for command in commands:
                try:
                    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
                    if result.returncode == 0 and output_path.exists() and output_path.stat().st_size > 0:
                        return output_path
                except Exception:
                    continue
            return None
        finally:
            if temp_input_path and temp_input_path.exists():
                try:
                    temp_input_path.unlink()
                except OSError:
                    pass

    def _build_pdbqt_commands(self, input_path: Path, output_path: Path, kind: str) -> Tuple[List[List[str]], Optional[Path]]:
        commands: List[List[str]] = []
        temp_input_path: Optional[Path] = None

        if kind == "receptor":
            mk_prepare_receptor = self._resolve_cli("mk_prepare_receptor")
            temp_input_path = self._build_meeko_receptor_input(input_path, output_path)
            receptor_input = temp_input_path or input_path
            if mk_prepare_receptor:
                commands.append(
                    self._cli_command(
                        mk_prepare_receptor,
                        "--read_pdb",
                        str(receptor_input),
                        "--default_altloc",
                        "A",
                        "-a",
                        "-p",
                        str(output_path),
                    )
                )
            commands.append(["prepare_receptor", "-r", str(input_path), "-o", str(output_path)])
        else:
            mk_prepare_ligand = self._resolve_cli("mk_prepare_ligand")
            temp_input_path = self._build_meeko_ligand_input(input_path, output_path)
            if mk_prepare_ligand and temp_input_path:
                commands.append(self._cli_command(mk_prepare_ligand, "-i", str(temp_input_path), "-o", str(output_path)))
            commands.append(["prepare_ligand", "-l", str(input_path), "-o", str(output_path)])

        commands.append(["obabel", str(input_path), "-O", str(output_path)])
        return commands, temp_input_path

    def _resolve_cli(self, base_name: str) -> Optional[Path]:
        exe_suffix = ".exe" if os.name == "nt" else ""
        script_dir = Path(sys.executable).resolve().parent
        candidates = [
            script_dir / f"{base_name}{exe_suffix}",
            script_dir / f"{base_name}.py",
        ]
        for candidate in candidates:
            if candidate.exists():
                return candidate

        found = shutil.which(base_name) or shutil.which(f"{base_name}{exe_suffix}")
        return Path(found) if found else None

    def _cli_command(self, executable: Path, *args: str) -> List[str]:
        if executable.suffix.lower() == ".py":
            return [sys.executable, str(executable), *args]
        return [str(executable), *args]

    def _build_meeko_ligand_input(self, input_path: Path, output_path: Path) -> Optional[Path]:
        if Chem is None:
            return None
        try:
            mol = Chem.MolFromPDBFile(str(input_path), removeHs=False, sanitize=True)
        except Exception:
            return None
        if mol is None:
            return None

        try:
            mol = self._select_main_fragment(mol)
            mol = Chem.AddHs(mol, addCoords=True)
            temp_mol_path = output_path.with_suffix(".mol")
            Chem.MolToMolFile(mol, str(temp_mol_path))
            return temp_mol_path
        except Exception:
            return None

    def _build_meeko_receptor_input(self, input_path: Path, output_path: Path) -> Optional[Path]:
        try:
            lines = read_text_lines(input_path)
        except Exception:
            return None

        keep_records = {"HEADER", "TITLE", "REMARK", "DBREF", "SEQRES", "COMPND", "SOURCE", "ATOM", "TER", "END"}
        filtered_lines = [line for line in lines if line[:6].strip() in keep_records]
        if not any(line.startswith("ATOM") for line in filtered_lines):
            return None

        temp_pdb_path = output_path.with_suffix(".pdb")
        try:
            write_text_file(temp_pdb_path, "".join(filtered_lines))
            return temp_pdb_path
        except Exception:
            return None

    def _select_main_fragment(self, mol: "Chem.Mol") -> "Chem.Mol":
        fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        if len(fragments) <= 1:
            return mol
        return max(
            fragments,
            key=lambda frag: (frag.GetNumHeavyAtoms(), frag.GetNumAtoms()),
        )

    def structure_metrics_to_row(self, prepared: PreparedStructure) -> Dict[str, str]:
        center_x, center_y, center_z = ("", "", "")
        if prepared.pocket_center:
            center_x = f"{prepared.pocket_center[0]:.3f}"
            center_y = f"{prepared.pocket_center[1]:.3f}"
            center_z = f"{prepared.pocket_center[2]:.3f}"

        return {
            "clean_structure_path": str(prepared.clean_structure_path),
            "receptor_pdb_path": str(prepared.receptor_pdb_path),
            "ligand_pdb_path": str(prepared.ligand_pdb_path) if prepared.ligand_pdb_path else "",
            "receptor_pdbqt_path": str(prepared.receptor_pdbqt_path) if prepared.receptor_pdbqt_path else "",
            "ligand_pdbqt_path": str(prepared.ligand_pdbqt_path) if prepared.ligand_pdbqt_path else "",
            "chain_ids": "|".join(prepared.chain_ids),
            "chain_rmsd_a": f"{prepared.chain_rmsd:.3f}" if prepared.chain_rmsd is not None else "",
            "cofactors_kept": "|".join(prepared.cofactors_kept),
            "removed_waters": str(prepared.removed_waters),
            "removed_ions": str(prepared.removed_ions),
            "removed_other_hets": str(prepared.removed_other_hets),
            "pocket_method": prepared.pocket_method,
            "pocket_center_x": center_x,
            "pocket_center_y": center_y,
            "pocket_center_z": center_z,
            "pocket_volume_a3": f"{prepared.pocket_volume:.3f}" if prepared.pocket_volume is not None else "",
            "druggable": (
                "yes" if prepared.pocket_volume is not None and prepared.pocket_volume >= self.pocket_volume_threshold else "no"
            ),
            "structure_quality": assess_structure_quality(prepared.chain_rmsd, prepared.pocket_volume, self.pocket_volume_threshold),
        }

    def final_status(self, row: Dict[str, str]) -> str:
        seq_ok = row.get("sequence_status") == "downloaded"
        struct_ok = row.get("structure_status") == "downloaded"
        if seq_ok and struct_ok:
            return "complete"
        if seq_ok:
            return "sequence_only"
        if struct_ok:
            return "structure_only"
        return "not_found"

    def write_metadata(self, spec: TargetSpec, row: Dict[str, str]) -> None:
        metadata_path = self.layout.metadata_root / f"{row['request_id']}.json"
        payload = {
            "panel_entry": asdict(spec),
            "run_id": self.layout.run_id,
            "sources": {
                "sequence": row.get("sequence_source", ""),
                "sequence_url": row.get("sequence_source_url", ""),
                "structure": row.get("structure_source", ""),
                "structure_url": row.get("structure_source_url", ""),
            },
            "checksums": {
                "sequence_sha256": row.get("sequence_hash", ""),
                "structure_sha256": row.get("structure_hash", ""),
            },
            "artifacts": row,
            "license_note": "Solo se almacenan datos de fuentes abiertas (UniProt, NCBI, RCSB, AlphaFold).",
            "generated_at": datetime.now().isoformat(timespec="seconds"),
        }
        write_json_file(metadata_path, payload)

    def _write_summary(self, rows: List[Dict[str, str]]) -> None:
        merged = merge_csv_rows(SUMMARY_CSV, rows, "request_id", summary_fieldnames())
        write_csv(SUMMARY_CSV, merged, summary_fieldnames())
        write_csv(REPOSITORY_SUMMARY_CSV, merged, summary_fieldnames())
        self.logger.info(f"Resumen actualizado: {SUMMARY_CSV}")

    def _empty_summary_row(self, spec: TargetSpec) -> Dict[str, str]:
        return {
            "request_id": sanitize_identifier(spec.label or spec.query),
            "query": spec.query,
            "input_label": spec.label,
            "gene": spec.gene,
            "organism": spec.organism,
            "disease": spec.disease,
            "target_type": spec.target_type,
            "therapeutic_relevance": spec.therapeutic_relevance,
            "requested_uniprot_id": spec.uniprot_id,
            "requested_ncbi_id": spec.ncbi_id,
            "preferred_structure": spec.preferred_structure,
            "preferred_chain": spec.preferred_chain,
            "structure_source_preference": spec.structure_source,
            "resolved_label": spec.label or spec.query,
            "sequence_status": "",
            "sequence_source": "",
            "sequence_source_url": "",
            "sequence_accession": "",
            "sequence_length": "",
            "sequence_reviewed": "",
            "sequence_evidence": "",
            "sequence_hash": "",
            "fasta_path": "",
            "sequence_duplicate_of": "",
            "structure_status": "",
            "structure_source": "",
            "structure_source_url": "",
            "structure_id": "",
            "structure_model_version": "",
            "structure_hash": "",
            "raw_structure_path": "",
            "clean_structure_path": "",
            "receptor_pdb_path": "",
            "ligand_pdb_path": "",
            "receptor_pdbqt_path": "",
            "ligand_pdbqt_path": "",
            "structure_duplicate_of": "",
            "chain_ids": "",
            "chain_rmsd_a": "",
            "cofactors_kept": "",
            "removed_waters": "",
            "removed_ions": "",
            "removed_other_hets": "",
            "pocket_method": "",
            "pocket_center_x": "",
            "pocket_center_y": "",
            "pocket_center_z": "",
            "pocket_volume_a3": "",
            "druggable": "",
            "structure_quality": "",
            "status": "",
            "message": "",
            "run_id": self.layout.run_id,
            "updated_at": datetime.now().isoformat(timespec="seconds"),
        }

    def _error_row(self, spec: TargetSpec, message: str) -> Dict[str, str]:
        row = self._empty_summary_row(spec)
        row["status"] = "error"
        row["message"] = message
        return row

    def _http_get(
        self,
        url: str,
        api_bucket: str,
        expected_statuses: Iterable[int],
        **kwargs,
    ) -> Optional[requests.Response]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait(api_bucket)
            try:
                response = self._get_session(trust_env=not self._disable_env_proxy).get(
                    url,
                    timeout=self.timeout,
                    **kwargs,
                )
                if response.status_code in expected_statuses:
                    return response
                if response.status_code == 404:
                    return response
                if response.status_code == 429:
                    sleep_for = backoff_seconds(attempt, self.delay_seconds, multiplier=2.0)
                    self.logger.warning(f"{api_bucket}: rate limit, esperando {sleep_for:.2f}s")
                    time.sleep(sleep_for)
                    continue
                self.logger.warning(f"{api_bucket}: HTTP {response.status_code} en {url}")
            except requests.exceptions.ProxyError as exc:
                if not self._disable_env_proxy:
                    self._disable_env_proxy = True
                    self.logger.warning(
                        f"{api_bucket}: proxy de entorno no responde, reintentando sin proxies configurados: {exc}"
                    )
                    continue
                self.logger.warning(f"{api_bucket}: fallo de proxy en intento {attempt}: {exc}")
            except requests.RequestException as exc:
                self.logger.warning(f"{api_bucket}: fallo de conexión en intento {attempt}: {exc}")
            if attempt < self.max_retries:
                time.sleep(backoff_seconds(attempt, self.delay_seconds))
        return None

    def _http_post(
        self,
        url: str,
        api_bucket: str,
        expected_statuses: Iterable[int],
        **kwargs,
    ) -> Optional[requests.Response]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait(api_bucket)
            try:
                response = self._get_session(trust_env=not self._disable_env_proxy).post(
                    url,
                    timeout=self.timeout,
                    **kwargs,
                )
                if response.status_code in expected_statuses:
                    return response
                if response.status_code == 404:
                    return response
                if response.status_code == 429:
                    sleep_for = backoff_seconds(attempt, self.delay_seconds, multiplier=2.0)
                    self.logger.warning(f"{api_bucket}: rate limit, esperando {sleep_for:.2f}s")
                    time.sleep(sleep_for)
                    continue
                self.logger.warning(f"{api_bucket}: HTTP {response.status_code} en {url}")
            except requests.exceptions.ProxyError as exc:
                if not self._disable_env_proxy:
                    self._disable_env_proxy = True
                    self.logger.warning(
                        f"{api_bucket}: proxy de entorno no responde, reintentando sin proxies configurados: {exc}"
                    )
                    continue
                self.logger.warning(f"{api_bucket}: fallo de proxy en intento {attempt}: {exc}")
            except requests.RequestException as exc:
                self.logger.warning(f"{api_bucket}: fallo de conexión en intento {attempt}: {exc}")
            if attempt < self.max_retries:
                time.sleep(backoff_seconds(attempt, self.delay_seconds))
        return None


def split_pdb_content(lines: Sequence[str]) -> Tuple[List[str], List[str], List[str], Dict[str, int], List[str], List[str]]:
    header_lines: List[str] = []
    receptor_lines: List[str] = []
    ligand_lines: List[str] = []
    clean_lines: List[str] = []
    chain_ids = set()
    cofactors_kept = set()
    stats = {"waters": 0, "ions": 0, "other_hets": 0}

    for line in lines:
        record = line[:6].strip()
        if len(line) < 22:
            if record in {"HEADER", "TITLE", "REMARK", "DBREF", "SEQRES", "COMPND", "SOURCE"}:
                header_lines.append(line)
            continue

        if record in {"HEADER", "TITLE", "REMARK", "DBREF", "SEQRES", "COMPND", "SOURCE"}:
            header_lines.append(line)
            continue

        if record not in {"ATOM", "HETATM"}:
            continue

        resname = line[17:20].strip()
        chain_id = line[21].strip()
        if chain_id:
            chain_ids.add(chain_id)

        if record == "ATOM":
            receptor_lines.append(line)
            clean_lines.append(line)
            continue

        if resname in WATER_NAMES:
            stats["waters"] += 1
            continue
        if resname in COMMON_IONS:
            stats["ions"] += 1
            continue
        if resname in COMMON_COFACTORS:
            receptor_lines.append(line)
            clean_lines.append(line)
            cofactors_kept.add(resname)
            continue

        ligand_lines.append(line)
        stats["other_hets"] += 1

    receptor_lines = header_lines + receptor_lines + ["END\n"]
    clean_lines = header_lines + clean_lines + ligand_lines + ["END\n"]
    if ligand_lines:
        ligand_lines = header_lines + ligand_lines + ["END\n"]

    return receptor_lines, ligand_lines, clean_lines, stats, sorted(chain_ids), sorted(cofactors_kept)


def extract_atom_coordinates(pdb_path: Path) -> List[Tuple[float, float, float]]:
    coords = []
    for line in read_text_lines(pdb_path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            except ValueError:
                continue
    return coords


def calculate_centroid(coords: Sequence[Tuple[float, float, float]]) -> Tuple[float, float, float]:
    n = len(coords)
    return (
        sum(c[0] for c in coords) / n,
        sum(c[1] for c in coords) / n,
        sum(c[2] for c in coords) / n,
    )


def estimate_pocket_volume(coords: Sequence[Tuple[float, float, float]], padding: float) -> float:
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    dx = (max(xs) - min(xs)) + padding
    dy = (max(ys) - min(ys)) + padding
    dz = (max(zs) - min(zs)) + padding
    return dx * dy * dz


def calculate_chain_centroid_rmsd(receptor_path: Path) -> Optional[float]:
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("target", receptor_path)
    except Exception:
        return None

    model = next(structure.get_models(), None)
    if model is None:
        return None

    chain_centroids = []
    for chain in model:
        coords = []
        for residue in chain:
            if residue.resname.strip() not in STANDARD_AMINO_ACIDS:
                continue
            if "CA" in residue:
                coords.append(residue["CA"].coord)
        if coords:
            chain_centroids.append((
                sum(c[0] for c in coords) / len(coords),
                sum(c[1] for c in coords) / len(coords),
                sum(c[2] for c in coords) / len(coords),
            ))

    if len(chain_centroids) < 2:
        return None

    ref = chain_centroids[0]
    distances = [math.dist(ref, centroid) for centroid in chain_centroids[1:]]
    return sum(distances) / len(distances)


def assess_structure_quality(chain_rmsd: Optional[float], pocket_volume: Optional[float], threshold: float) -> str:
    rmsd_ok = chain_rmsd is None or chain_rmsd < 2.0
    pocket_ok = pocket_volume is None or pocket_volume >= threshold
    if rmsd_ok and pocket_ok:
        return "pass"
    if not rmsd_ok and not pocket_ok:
        return "fail_rmsd_and_pocket"
    if not rmsd_ok:
        return "fail_rmsd"
    return "fail_pocket"


def build_layout(run_id: str) -> RunLayout:
    raw_root = DATA_DIR / "raw" / run_id
    clean_root = DATA_DIR / "clean" / run_id
    metadata_root = DATA_DIR / "metadata" / run_id
    layout = RunLayout(
        run_id=run_id,
        raw_root=raw_root,
        clean_root=clean_root,
        metadata_root=metadata_root,
        fasta_dir=raw_root / "fasta",
        structures_original_dir=raw_root / "structures" / "original",
        structures_clean_dir=clean_root / "structures" / "clean",
        structures_receptor_dir=clean_root / "structures" / "receptor",
        structures_ligand_dir=clean_root / "structures" / "ligand",
        pdbqt_receptor_dir=clean_root / "pdbqt" / "receptor",
        pdbqt_ligand_dir=clean_root / "pdbqt" / "ligand",
        pocket_dir=clean_root / "pocket",
    )
    for path in [
        raw_root,
        clean_root,
        metadata_root,
        layout.fasta_dir,
        layout.structures_original_dir,
        layout.structures_clean_dir,
        layout.structures_receptor_dir,
        layout.structures_ligand_dir,
        layout.pdbqt_receptor_dir,
        layout.pdbqt_ligand_dir,
        layout.pocket_dir,
        REPOSITORY_DIR,
        CACHE_DIR,
    ]:
        path.mkdir(parents=True, exist_ok=True)
    return layout


def load_panel(panel_path: Path) -> List[TargetSpec]:
    with open(panel_path, "r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    items = data.get("targets", [])
    specs = []
    for item in items:
        if not item or not item.get("query"):
            continue
        specs.append(
            TargetSpec(
                query=str(item.get("query", "")).strip(),
                label=str(item.get("label", "")).strip(),
                uniprot_id=str(item.get("uniprot_id", "")).strip(),
                ncbi_id=str(item.get("ncbi_id", "")).strip(),
                gene=str(item.get("gene", "")).strip(),
                organism=str(item.get("organism", "")).strip(),
                disease=str(item.get("disease", "")).strip(),
                target_type=str(item.get("target_type", "")).strip(),
                preferred_structure=str(item.get("preferred_structure", "")).strip(),
                structure_source=str(item.get("structure_source", "")).strip(),
                preferred_chain=str(item.get("preferred_chain", "")).strip(),
                last_updated=str(item.get("last_updated", "")).strip(),
                therapeutic_relevance=str(item.get("therapeutic_relevance", "")).strip(),
                reviewed_required=bool(item.get("reviewed_required", True)),
                evidence_required=bool(item.get("evidence_required", True)),
                notes=str(item.get("notes", "")).strip(),
            )
        )
    return specs


def setup_logging(verbose: bool, run_id: str) -> logging.Logger:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("TargetRepository")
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

    file_handler = logging.FileHandler(LOG_DIR / f"target_repository_{run_id}.log", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    return logger


def build_uniprot_query(spec: TargetSpec) -> str:
    term = spec.uniprot_id or spec.gene or spec.query
    term = term.strip()
    if not term:
        return ""
    parts = [f"({term})"]
    if spec.organism:
        parts.append(f'organism_name:"{spec.organism}"')
    if spec.reviewed_required:
        parts.append("reviewed:true")
    return " AND ".join(parts)


def build_ncbi_query(spec: TargetSpec) -> str:
    term = spec.gene or spec.query
    term = term.strip()
    if not term:
        return ""
    if spec.organism:
        return f"{term} AND {spec.organism}[Organism]"
    return term


def build_rcsb_search_queries(spec: TargetSpec, sequence_record: Optional[SequenceRecord]) -> List[Dict]:
    queries: List[Dict] = []

    text_terms = []
    if spec.gene:
        text_terms.append(spec.gene)
    if spec.query and spec.query not in text_terms:
        text_terms.append(spec.query)
    if sequence_record and sequence_record.accession and sequence_record.accession not in text_terms:
        text_terms.append(sequence_record.accession)
    if spec.uniprot_id and spec.uniprot_id not in text_terms:
        text_terms.append(spec.uniprot_id)

    organism = spec.organism.strip()

    for term in text_terms:
        nodes = []
        if organism:
            nodes.append(
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                        "operator": "contains_phrase",
                        "value": organism,
                    },
                }
            )
        nodes.append(
            {
                "type": "terminal",
                "service": "full_text",
                "parameters": {"value": term},
            }
        )
        queries.append(
            {
                "query": {
                    "type": "group",
                    "logical_operator": "and",
                    "nodes": nodes,
                },
                "return_type": "entry",
                "request_options": {
                    "paginate": {"start": 0, "rows": 10},
                    "results_verbosity": "compact",
                },
            }
        )

    if organism and spec.query:
        queries.append(
            {
                "query": {
                    "type": "group",
                    "logical_operator": "and",
                    "nodes": [
                        {
                            "type": "terminal",
                            "service": "text",
                            "parameters": {
                                "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                                "operator": "contains_phrase",
                                "value": organism,
                            },
                        },
                        {
                            "type": "terminal",
                            "service": "text",
                            "parameters": {
                                "attribute": "rcsb_polymer_entity.rcsb_macromolecular_names_combined.name",
                                "operator": "contains_phrase",
                                "value": spec.query,
                            },
                        },
                    ],
                },
                "return_type": "entry",
                "request_options": {
                    "paginate": {"start": 0, "rows": 10},
                    "results_verbosity": "compact",
                },
            }
        )

    return queries


def extract_uniprot_organism(payload: Dict) -> str:
    organism = payload.get("organism", {})
    return organism.get("scientificName") or ""


def extract_uniprot_evidence(payload: Dict) -> str:
    comments = payload.get("comments", [])
    if comments:
        return "reviewed_commentary"
    protein_existence = payload.get("proteinExistence", "")
    if isinstance(protein_existence, dict):
        return str(protein_existence.get("value", ""))
    return str(protein_existence or "")


def summary_fieldnames() -> List[str]:
    return [
        "request_id", "query", "input_label", "gene", "organism", "disease", "target_type",
        "therapeutic_relevance", "requested_uniprot_id", "requested_ncbi_id", "preferred_structure",
        "preferred_chain", "structure_source_preference", "resolved_label", "sequence_status",
        "sequence_source", "sequence_source_url", "sequence_accession", "sequence_length",
        "sequence_reviewed", "sequence_evidence", "sequence_hash", "fasta_path",
        "sequence_duplicate_of", "structure_status", "structure_source", "structure_source_url",
        "structure_id", "structure_model_version", "structure_hash", "raw_structure_path",
        "clean_structure_path", "receptor_pdb_path", "ligand_pdb_path", "receptor_pdbqt_path",
        "ligand_pdbqt_path", "structure_duplicate_of", "chain_ids", "chain_rmsd_a",
        "cofactors_kept", "removed_waters", "removed_ions", "removed_other_hets", "pocket_method",
        "pocket_center_x", "pocket_center_y", "pocket_center_z", "pocket_volume_a3", "druggable",
        "structure_quality", "status", "message", "run_id", "updated_at",
    ]


def merge_csv_rows(csv_path: Path, new_rows: List[Dict[str, str]], key_field: str, fieldnames: List[str]) -> List[Dict[str, str]]:
    merged: Dict[str, Dict[str, str]] = {}
    if csv_path.exists():
        try:
            with open(csv_path, "r", newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle)
                for row in reader:
                    key = row.get(key_field, "")
                    if key:
                        merged[key] = {field: row.get(field, "") for field in fieldnames}
        except Exception:
            merged = {}
    for row in new_rows:
        merged[row[key_field]] = {field: row.get(field, "") for field in fieldnames}
    return list(merged.values())


def write_csv(csv_path: Path, rows: List[Dict[str, str]], fieldnames: List[str]) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_text_file(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(content)


def write_json_file(path: Path, payload: Dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def read_text_lines(path: Path) -> List[str]:
    with open(path, "r", encoding="utf-8") as handle:
        return handle.readlines()


def sanitize_filename(text: str) -> str:
    cleaned = re.sub(r"[^\w.-]+", "_", text.strip())
    cleaned = re.sub(r"_+", "_", cleaned).strip("._")
    return cleaned or "target"


def sanitize_identifier(text: str) -> str:
    return sanitize_filename(text).lower()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def looks_like_uniprot_accession(value: str) -> bool:
    return bool(UNIPROT_ACCESSION_RE.match((value or "").strip()))


def looks_like_pdb_id(value: str) -> bool:
    return bool(PDB_ID_RE.match((value or "").strip()))


def unique_values(values: Iterable[str]) -> List[str]:
    seen = set()
    output = []
    for value in values:
        key = value.strip().upper()
        if value and key not in seen:
            seen.add(key)
            output.append(value)
    return output


def append_message(message: str, extra: str) -> str:
    return extra if not message else f"{message} | {extra}"


def backoff_seconds(attempt: int, base_delay: float, multiplier: float = 1.5) -> float:
    return base_delay * (multiplier ** max(0, attempt - 1))


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Repositorio robusto de targets para Apolo")
    parser.add_argument("--panel", default=str(DEFAULT_PANEL_PATH), help="YAML del panel de targets")
    parser.add_argument("--query", action="append", help="Consulta individual, puede repetirse")
    parser.add_argument("--label", help="Etiqueta de consulta individual")
    parser.add_argument("--uniprot-id", help="UniProt ID forzado")
    parser.add_argument("--ncbi-id", help="NCBI protein ID forzado")
    parser.add_argument("--gene", help="Símbolo génico")
    parser.add_argument("--organism", help="Organismo")
    parser.add_argument("--disease", help="Enfermedad")
    parser.add_argument("--target-type", help="host o pathogen")
    parser.add_argument("--pdb-id", help="PDB preferido")
    parser.add_argument("--structure-source", help="rcsb o alphafold")
    parser.add_argument("--preferred-chain", help="Cadena preferida")
    parser.add_argument("--entrez-email", default=os.environ.get("ENTREZ_EMAIL", "apolo@bioinformatics.local"))
    parser.add_argument("--delay-seconds", type=float, default=DEFAULT_DELAY)
    parser.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT)
    parser.add_argument("--max-retries", type=int, default=DEFAULT_MAX_RETRIES)
    parser.add_argument("--min-sequence-length", type=int, default=DEFAULT_MIN_SEQUENCE_LENGTH)
    parser.add_argument("--max-x-ratio", type=float, default=DEFAULT_MAX_X_RATIO)
    parser.add_argument("--pocket-padding", type=float, default=DEFAULT_POCKET_PADDING)
    parser.add_argument("--pocket-volume-threshold", type=float, default=DEFAULT_POCKET_THRESHOLD)
    parser.add_argument("--max-workers", type=int, default=DEFAULT_MAX_WORKERS)
    parser.add_argument("--run-id", help="Sobrescribe el identificador de corrida YYYYMMDD")
    parser.add_argument("--verbose", action="store_true")
    return parser


def build_specs_from_args(args: argparse.Namespace) -> List[TargetSpec]:
    specs: List[TargetSpec] = []
    panel_path = Path(args.panel)
    if panel_path.exists():
        specs.extend(load_panel(panel_path))
    if args.query:
        for query in args.query:
            specs.append(
                TargetSpec(
                    query=query,
                    label=args.label or "",
                    uniprot_id=args.uniprot_id or "",
                    ncbi_id=args.ncbi_id or "",
                    gene=args.gene or "",
                    organism=args.organism or "",
                    disease=args.disease or "",
                    target_type=args.target_type or "",
                    preferred_structure=args.pdb_id or "",
                    structure_source=args.structure_source or "",
                    preferred_chain=args.preferred_chain or "",
                )
            )
    return specs


def print_run_summary(results: List[Dict[str, str]], layout: RunLayout) -> None:
    total = len(results)
    complete = sum(1 for row in results if row["status"] == "complete")
    sequence_only = sum(1 for row in results if row["status"] == "sequence_only")
    structure_only = sum(1 for row in results if row["status"] == "structure_only")
    failed = sum(1 for row in results if row["status"] in {"not_found", "error"})
    druggable = sum(1 for row in results if row.get("druggable") == "yes")
    print("=" * 80)
    print("RESUMEN REFINADO DE TARGETS")
    print("=" * 80)
    print(f"Run ID: {layout.run_id}")
    print(f"Targets procesados: {total}")
    print(f"Completos: {complete}")
    print(f"Solo secuencia: {sequence_only}")
    print(f"Solo estructura: {structure_only}")
    print(f"Fallidos: {failed}")
    print(f"Pocket druggable >= umbral: {druggable}")
    print(f"Raw versionado: {layout.raw_root}")
    print(f"Clean versionado: {layout.clean_root}")
    print(f"Metadata: {layout.metadata_root}")
    print(f"Resumen: {SUMMARY_CSV}")
    print("=" * 80)


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()
    run_id = args.run_id or datetime.now().strftime("%Y%m%d")
    layout = build_layout(run_id)
    logger = setup_logging(args.verbose, run_id)

    specs = build_specs_from_args(args)
    if not specs:
        parser.error("No se encontraron targets en el panel ni en argumentos directos")

    repository = TargetRepository(
        logger=logger,
        layout=layout,
        email=args.entrez_email,
        delay_seconds=args.delay_seconds,
        timeout=args.timeout,
        max_retries=args.max_retries,
        min_sequence_length=args.min_sequence_length,
        max_x_ratio=args.max_x_ratio,
        pocket_padding=args.pocket_padding,
        pocket_volume_threshold=args.pocket_volume_threshold,
        max_workers=args.max_workers,
    )
    results = repository.process_targets(specs)
    print_run_summary(results, layout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
