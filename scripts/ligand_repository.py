#!/usr/bin/env python3
"""
Repositorio refinado de ligandos botánicos para Apolo.

Características:
- Carga especies y compuestos curados desde config/botanical_sources.yaml.
- Versiona cada corrida en data/ligands/vYYYYMMDD/.
- Resuelve compuestos con PubChem como fuente principal.
- Sanitiza SMILES, preserva estereoquímica y calcula descriptores RDKit.
- Aplica filtros fisicoquímicos suaves y elimina duplicados.
- Clusteriza por Tanimoto (Morgan r=2, 2048 bits) para controlar redundancia.
- Genera biblioteca consolidada, metadata JSON y resumen estadístico.
"""

from __future__ import annotations

import argparse
import csv
import html
import hashlib
import io
import json
import logging
import os
import re
import sys
import time
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import requests
import yaml

OPTIONAL_DEPENDENCY_ERRORS: Dict[str, Exception] = {}
PROXY_ENV_KEYS = (
    "HTTP_PROXY",
    "HTTPS_PROXY",
    "ALL_PROXY",
    "http_proxy",
    "https_proxy",
    "all_proxy",
)

try:
    import pubchempy as pcp
except ModuleNotFoundError as exc:
    pcp = None
    OPTIONAL_DEPENDENCY_ERRORS["pubchempy"] = exc

try:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
    from rdkit.ML.Cluster import Butina
except ModuleNotFoundError as exc:
    Chem = None
    DataStructs = None
    AllChem = None
    Crippen = None
    Descriptors = None
    Lipinski = None
    rdFingerprintGenerator = None
    rdMolDescriptors = None
    Butina = None
    OPTIONAL_DEPENDENCY_ERRORS["rdkit"] = exc


BASE_DIR = Path(__file__).resolve().parent.parent
LIGANDS_DIR = BASE_DIR / "data" / "ligands"
LOG_DIR = BASE_DIR / "logs"
DEFAULT_SOURCES_PATH = BASE_DIR / "config" / "botanical_sources.yaml"

DEFAULT_DELAY = 0.5
DEFAULT_MAX_RETRIES = 3
DEFAULT_TANIMOTO_CUTOFF = 0.85
DEFAULT_MIN_MW = 100.0
DEFAULT_MAX_MW = 800.0
DEFAULT_MIN_LOGP = -2.0
DEFAULT_MAX_LOGP = 6.0
DEFAULT_MAX_HBA = 15
DEFAULT_MAX_HBD = 10
DEFAULT_SOURCE_PRIORITY = ("pubchem", "lotus", "coconut")
LOTUS_SEARCH_URL = "https://lotus.naturalproducts.net/api/search/simple"
COCONUT_SEARCH_URL = "https://coconut.naturalproducts.net/api/search"
NPASS_SEARCH_URL = "https://bidd.group/NPASS-2018/search_compound.php"
NPASS_COMPOUND_URL = "https://bidd.group/NPASS-2018/compound.php"
MORGAN_GENERATOR = (
    rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    if rdFingerprintGenerator is not None
    else None
)


@dataclass
class BotanicalCompoundSpec:
    compound_name: str
    plant_part: str = ""
    reported_activity: str = ""
    notes: str = ""
    pubchem_cid: str = ""


@dataclass
class BotanicalSource:
    species: str
    taxonomy_id: str = ""
    region: str = ""
    evidence: str = ""
    compounds: List[BotanicalCompoundSpec] = field(default_factory=list)


@dataclass
class LigandRequest:
    query: str
    label: str = ""
    pubchem_cid: str = ""
    plant_source: str = ""
    plant_part: str = ""
    taxonomy_id: str = ""
    region: str = ""
    reported_activity: str = ""
    evidence: str = ""
    notes: str = ""


@dataclass
class LigandRecord:
    query: str
    source: str
    cid: str = ""
    source_record_id: str = ""
    source_url: str = ""
    title: str = ""
    canonical_smiles: str = ""
    isomeric_smiles: str = ""
    identity_smiles: str = ""
    inchikey: str = ""
    iupac_name: str = ""
    molecular_formula: str = ""
    molecular_weight: float = 0.0
    synonyms: str = ""
    plant_source: str = ""
    plant_part: str = ""
    taxonomy_id: str = ""
    region: str = ""
    reported_activity: str = ""
    evidence: str = ""
    notes: str = ""
    logp: float = 0.0
    hba: int = 0
    hbd: int = 0
    rotatable_bonds: int = 0
    tpsa: float = 0.0
    ring_count: int = 0
    heavy_atom_count: int = 0
    valid_rdkit: bool = False
    fingerprint_bits: str = ""
    fingerprint_density: float = 0.0
    np_score_proxy: float = 0.0


@dataclass
class RunLayout:
    run_id: str
    root: Path
    raw_dir: Path
    clean_dir: Path
    metadata_dir: Path
    stats_dir: Path
    summary_csv: Path
    library_csv: Path
    clusters_csv: Path
    stats_json: Path
    index_json: Path


class RateLimiter:
    def __init__(self, delay_seconds: float):
        self.delay_seconds = max(0.0, delay_seconds)
        self._last_call: Dict[str, float] = {}

    def wait(self, bucket: str) -> None:
        last = self._last_call.get(bucket)
        now = time.time()
        elapsed = 0.0 if last is None else now - last
        if elapsed < self.delay_seconds:
            time.sleep(self.delay_seconds - elapsed)
        self._last_call[bucket] = time.time()


def missing_runtime_dependencies() -> List[str]:
    missing = []
    if "pubchempy" in OPTIONAL_DEPENDENCY_ERRORS:
        missing.append("pubchempy")
    if "rdkit" in OPTIONAL_DEPENDENCY_ERRORS or MORGAN_GENERATOR is None:
        missing.append("rdkit")
    return missing


def ensure_runtime_dependencies() -> None:
    missing = missing_runtime_dependencies()
    if missing:
        details = ", ".join(sorted(missing))
        raise RuntimeError(
            "Faltan dependencias opcionales requeridas para ligand_repository.py: "
            f"{details}. Instala PubChemPy con pip y RDKit con conda o un wheel compatible."
        )


def proxy_env_is_configured() -> bool:
    return any(os.environ.get(key) for key in PROXY_ENV_KEYS)


def looks_like_proxy_error(exc: Exception) -> bool:
    message = str(exc).lower()
    return "proxy" in message or "127.0.0.1:9" in message or "winerror 10061" in message


@contextmanager
def without_proxy_env():
    previous = {key: os.environ.get(key) for key in PROXY_ENV_KEYS}
    try:
        for key in PROXY_ENV_KEYS:
            os.environ.pop(key, None)
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


class LigandRepository:
    def __init__(
        self,
        logger: logging.Logger,
        layout: RunLayout,
        delay_seconds: float = DEFAULT_DELAY,
        max_retries: int = DEFAULT_MAX_RETRIES,
        tanimoto_cutoff: float = DEFAULT_TANIMOTO_CUTOFF,
        source_priority: Sequence[str] = DEFAULT_SOURCE_PRIORITY,
    ):
        ensure_runtime_dependencies()
        self.logger = logger
        self.layout = layout
        self.delay_seconds = delay_seconds
        self.max_retries = max_retries
        self.tanimoto_cutoff = tanimoto_cutoff
        self.source_priority = [source.lower().strip() for source in source_priority if source]
        self.rate_limiter = RateLimiter(delay_seconds)
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": "Apolo-LigandRepository/2026.04"})
        self._disable_env_proxy = False
        self.index = self._load_index()

    def _load_index(self) -> Dict[str, Dict[str, str]]:
        if self.layout.index_json.exists():
            try:
                with open(self.layout.index_json, "r", encoding="utf-8") as handle:
                    data = json.load(handle)
                if isinstance(data, dict):
                    data.setdefault("inchikey", {})
                    data.setdefault("identity_smiles", {})
                    return data
            except Exception as exc:
                self.logger.warning(f"No se pudo leer ligand index: {exc}")
        return {"inchikey": {}, "identity_smiles": {}}

    def _save_index(self) -> None:
        with open(self.layout.index_json, "w", encoding="utf-8") as handle:
            json.dump(self.index, handle, indent=2, ensure_ascii=False)

    def process_requests(self, requests_list: Sequence[LigandRequest]) -> List[Dict[str, str]]:
        rows: List[Dict[str, str]] = []
        for idx, request in enumerate(requests_list, start=1):
            self.logger.info("=" * 80)
            self.logger.info(f"[{idx}/{len(requests_list)}] Procesando ligando: {request.label or request.query}")
            self.logger.info("=" * 80)
            rows.append(self.process_single_request(request))

        deduped_rows = self.deduplicate_rows(rows)
        clustered_rows = self.cluster_rows(deduped_rows)
        self._save_index()
        self.write_outputs(clustered_rows)
        return clustered_rows

    def process_single_request(self, request: LigandRequest) -> Dict[str, str]:
        row = self.empty_row(request)
        record = self.resolve_ligand(request)
        if not record:
            row["status"] = "not_found"
            row["message"] = f"Compuesto no encontrado en fuentes: {', '.join(self.source_priority)}"
            return row

        if not record.valid_rdkit:
            row["status"] = "invalid"
            row["message"] = "RDKit no pudo sanitizar el compuesto"
            return row

        filter_status, filter_reason = evaluate_soft_filters(record)
        compound_hash = sha256_text(record.inchikey or record.identity_smiles or record.canonical_smiles)
        metadata_path = self.persist_record(record)

        row.update(
            {
                "resolved_label": request.label or record.title or request.query,
                "status": "stored" if filter_status else "filtered",
                "filter_reason": filter_reason,
                "source": record.source,
                "pubchem_cid": record.cid,
                "source_record_id": record.source_record_id,
                "source_url": record.source_url,
                "canonical_smiles": record.canonical_smiles,
                "isomeric_smiles": record.isomeric_smiles,
                "identity_smiles": record.identity_smiles,
                "inchikey": record.inchikey,
                "iupac_name": record.iupac_name,
                "molecular_formula": record.molecular_formula,
                "molecular_weight": f"{record.molecular_weight:.4f}",
                "logp": f"{record.logp:.4f}",
                "hba": str(record.hba),
                "hbd": str(record.hbd),
                "rotatable_bonds": str(record.rotatable_bonds),
                "tpsa": f"{record.tpsa:.4f}",
                "ring_count": str(record.ring_count),
                "heavy_atom_count": str(record.heavy_atom_count),
                "fingerprint_density": f"{record.fingerprint_density:.6f}",
                "np_score_proxy": f"{record.np_score_proxy:.4f}",
                "synonyms": record.synonyms,
                "compound_hash": compound_hash,
                "compound_path": str(metadata_path),
                "plant_source": record.plant_source,
                "plant_part": record.plant_part,
                "taxonomy_id": record.taxonomy_id,
                "region": record.region,
                "reported_activity": record.reported_activity,
                "evidence": record.evidence,
                "notes": record.notes,
                "duplicate_of": "",
                "cluster_id": "",
                "is_cluster_representative": "",
            }
        )
        return row

    def resolve_ligand(self, request: LigandRequest) -> Optional[LigandRecord]:
        for source_name in self.source_priority:
            if source_name == "pubchem":
                if request.pubchem_cid:
                    compound = self.fetch_pubchem_by_cid(request.pubchem_cid)
                    if compound:
                        return compound_to_record(request, compound)
                compound = self.fetch_pubchem_by_name(request.query)
                if compound:
                    return compound_to_record(request, compound)
                continue

            external_record = self.fetch_external_record(source_name, request)
            if external_record:
                return external_record
        return None

    def fetch_external_record(self, source_name: str, request: LigandRequest) -> Optional[LigandRecord]:
        if source_name == "lotus":
            return self.fetch_lotus_by_name(request)
        if source_name == "coconut":
            return self.fetch_coconut_by_name(request)
        if source_name == "npass":
            return self.fetch_npass_by_name(request)
        self.logger.debug(f"Fuente de ligandos no reconocida: {source_name}")
        return None

    def fetch_pubchem_by_name(self, query: str) -> Optional[pcp.Compound]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait("pubchem")
            try:
                compounds = self._call_pubchem(lambda: pcp.get_compounds(query, "name"))
                return compounds[0] if compounds else None
            except Exception as exc:
                self.logger.warning(f"PubChem name intento {attempt}/{self.max_retries} fallo para '{query}': {exc}")
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
        return None

    def fetch_pubchem_by_cid(self, cid: str) -> Optional[pcp.Compound]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait("pubchem")
            try:
                return self._call_pubchem(lambda: pcp.Compound.from_cid(int(cid)))
            except Exception as exc:
                self.logger.warning(f"PubChem CID intento {attempt}/{self.max_retries} fallo para {cid}: {exc}")
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
        return None

    def fetch_lotus_by_name(self, request: LigandRequest) -> Optional[LigandRecord]:
        payload = self._http_get_json(
            bucket="lotus",
            url=LOTUS_SEARCH_URL,
            params={"query": request.query},
            source_name="LOTUS",
        )
        candidate = self._extract_best_candidate(payload, request.query)
        if not candidate:
            return None
        return external_candidate_to_record(
            request=request,
            candidate=candidate,
            source_name="LOTUS",
            source_record_id_keys=("lotus_id", "id", "wikidata_id"),
            source_url_template="https://lotus.naturalproducts.net/compound/{record_id}",
            smiles_keys=("isomeric_smiles", "smiles", "canonical_smiles"),
            name_keys=("name", "traditional_name", "wikidata_name"),
            synonym_keys=("synonyms", "all_synonyms"),
            formula_keys=("molecular_formula", "formula"),
            iupac_keys=("iupac_name",),
            inchikey_keys=("inchikey", "inchi_key"),
        )

    def fetch_coconut_by_name(self, request: LigandRequest) -> Optional[LigandRecord]:
        payload = self._http_post_json(
            bucket="coconut",
            url=COCONUT_SEARCH_URL,
            json_payload={"query": request.query, "limit": 10, "page": 1, "offset": 0},
            source_name="COCONUT",
        )
        candidate = self._extract_best_candidate(payload, request.query)
        if not candidate:
            return None
        return external_candidate_to_record(
            request=request,
            candidate=candidate,
            source_name="COCONUT",
            source_record_id_keys=("identifier", "coconut_id", "id"),
            source_url_template="https://coconut.naturalproducts.net/search?query={record_id}",
            smiles_keys=("canonical_smiles", "isomeric_smiles", "smiles"),
            name_keys=("name", "common_name", "traditional_name"),
            synonym_keys=("synonyms",),
            formula_keys=("molecular_formula", "formula"),
            iupac_keys=("iupac_name",),
            inchikey_keys=("inchikey", "inchi_key"),
        )

    def fetch_npass_by_name(self, request: LigandRequest) -> Optional[LigandRecord]:
        html_payload = self._http_post_text(
            bucket="npass",
            url=NPASS_SEARCH_URL,
            form_payload={"CompoundName": request.query, "search_by_property": "SEARCH"},
            source_name="NPASS",
        )
        candidate = self._extract_best_npass_candidate(html_payload, request.query)
        if not candidate:
            return None
        detail_payload = self.fetch_npass_detail(candidate.get("npass_id", ""))
        if detail_payload:
            candidate.update(detail_payload)
        return external_candidate_to_record(
            request=request,
            candidate=candidate,
            source_name="NPASS",
            source_record_id_keys=("npass_id",),
            source_url_template="https://bidd.group/NPASS-2018/compound.php?compoundID={record_id}",
            smiles_keys=("isomeric_smiles", "smiles", "canonical_smiles"),
            name_keys=("common_name", "name", "compound_name"),
            synonym_keys=("synonyms",),
            formula_keys=("molecular_formula", "formula"),
            iupac_keys=("iupac_name",),
            inchikey_keys=("inchikey", "inchi_key", "standard_inchikey"),
        )

    def _http_get_json(
        self,
        bucket: str,
        url: str,
        params: Optional[Dict[str, str]],
        source_name: str,
    ) -> Optional[object]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait(bucket)
            try:
                response = self._request("get", url, params=params, timeout=30)
                response.raise_for_status()
                return response.json()
            except requests.RequestException as exc:
                self.logger.warning(
                    f"{source_name} intento {attempt}/{self.max_retries} fallo para "
                    f"'{params.get('query', '') if params else ''}': {exc}"
                )
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
            except ValueError as exc:
                self.logger.warning(f"{source_name} devolvio JSON invalido para '{params}': {exc}")
                return None
        return None

    def _http_post_json(
        self,
        bucket: str,
        url: str,
        json_payload: Dict[str, object],
        source_name: str,
    ) -> Optional[object]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait(bucket)
            try:
                response = self._request("post", url, json=json_payload, timeout=30)
                response.raise_for_status()
                return response.json()
            except requests.RequestException as exc:
                self.logger.warning(f"{source_name} intento {attempt}/{self.max_retries} fallo para '{json_payload}': {exc}")
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
            except ValueError as exc:
                self.logger.warning(f"{source_name} devolvio JSON invalido para '{json_payload}': {exc}")
                return None
        return None

    def _http_post_text(
        self,
        bucket: str,
        url: str,
        form_payload: Dict[str, str],
        source_name: str,
    ) -> Optional[str]:
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait(bucket)
            try:
                response = self._request("post", url, data=form_payload, timeout=30)
                response.raise_for_status()
                return response.text
            except requests.RequestException as exc:
                self.logger.warning(f"{source_name} intento {attempt}/{self.max_retries} fallo para '{form_payload}': {exc}")
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
        return None

    def fetch_npass_detail(self, npass_id: str) -> Optional[Dict[str, object]]:
        if not npass_id:
            return None
        for attempt in range(1, self.max_retries + 1):
            self.rate_limiter.wait("npass")
            try:
                response = self._request("get", NPASS_COMPOUND_URL, params={"compoundID": npass_id}, timeout=30)
                response.raise_for_status()
                return parse_npass_detail(response.text, npass_id)
            except requests.RequestException as exc:
                self.logger.warning(f"NPASS detail intento {attempt}/{self.max_retries} fallo para {npass_id}: {exc}")
                if attempt < self.max_retries:
                    time.sleep(self.delay_seconds * attempt)
        return None

    def _request(self, method: str, url: str, **kwargs) -> requests.Response:
        session = self.session
        session.trust_env = not self._disable_env_proxy
        try:
            return session.request(method, url, **kwargs)
        except requests.exceptions.ProxyError:
            if self._disable_env_proxy:
                raise
            self._disable_env_proxy = True
            self.logger.warning("Proxy de entorno no responde, reintentando sin proxies configurados")
            session.trust_env = False
            return session.request(method, url, **kwargs)

    def _call_pubchem(self, operation):
        if self._disable_env_proxy:
            with without_proxy_env():
                return operation()
        try:
            return operation()
        except Exception as exc:
            if self._disable_env_proxy or not proxy_env_is_configured() or not looks_like_proxy_error(exc):
                raise
            self._disable_env_proxy = True
            self.logger.warning("PubChem detectó proxy inválido; reintentando sin proxies configurados")
            with without_proxy_env():
                return operation()

    def _extract_best_candidate(self, payload: object, query: str) -> Optional[Dict[str, object]]:
        candidates = self._coerce_candidate_list(payload)
        if not candidates:
            return None

        scored = []
        for candidate in candidates:
            score = score_external_candidate(candidate, query)
            if score > 0:
                scored.append((score, candidate))

        if not scored:
            return None

        scored.sort(key=lambda item: item[0], reverse=True)
        best_score, best_candidate = scored[0]
        if best_score < 90:
            self.logger.debug(f"Se descarta candidato externo por score bajo ({best_score}) para '{query}'")
            return None
        return best_candidate

    def _coerce_candidate_list(self, payload: object) -> List[Dict[str, object]]:
        if isinstance(payload, list):
            return [item for item in payload if isinstance(item, dict)]
        if not isinstance(payload, dict):
            return []

        if isinstance(payload.get("data"), dict) and isinstance(payload["data"].get("data"), list):
            return [item for item in payload["data"]["data"] if isinstance(item, dict)]
        for key in ("naturalProducts", "compounds", "results", "data", "items"):
            value = payload.get(key)
            if isinstance(value, list):
                return [item for item in value if isinstance(item, dict)]

        if any(key in payload for key in ("smiles", "canonical_smiles", "isomeric_smiles", "inchikey")):
            return [payload]
        return []

    def _extract_best_npass_candidate(self, html_payload: Optional[str], query: str) -> Optional[Dict[str, object]]:
        candidates = parse_npass_search_results(html_payload or "")
        if not candidates:
            return None
        scored = []
        for candidate in candidates:
            score = score_external_candidate(candidate, query)
            if score > 0:
                scored.append((score, candidate))
        if not scored:
            return None
        scored.sort(key=lambda item: item[0], reverse=True)
        best_score, best_candidate = scored[0]
        if best_score < 90:
            self.logger.debug(f"Se descarta candidato NPASS por score bajo ({best_score}) para '{query}'")
            return None
        return best_candidate

    def persist_record(self, record: LigandRecord) -> Path:
        base_name = sanitize_filename(record.plant_source or record.title or record.query or record.cid or "ligand")
        output_path = unique_path(self.layout.metadata_dir / f"{base_name}.json")
        write_json_file(output_path, asdict(record))
        return output_path

    def deduplicate_rows(self, rows: Sequence[Dict[str, str]]) -> List[Dict[str, str]]:
        deduped: List[Dict[str, str]] = []
        seen_inchikey: Dict[str, str] = {}
        seen_identity: Dict[str, str] = {}

        for row in rows:
            if row["status"] in {"not_found", "invalid"}:
                deduped.append(row)
                continue

            inchikey = row["inchikey"]
            identity_smiles = row["identity_smiles"]
            duplicate_of = ""

            if inchikey and inchikey in seen_inchikey:
                duplicate_of = seen_inchikey[inchikey]
            elif identity_smiles and identity_smiles in seen_identity:
                duplicate_of = seen_identity[identity_smiles]

            if duplicate_of:
                row["duplicate_of"] = duplicate_of
                row["status"] = "duplicate"
            else:
                if inchikey:
                    seen_inchikey[inchikey] = row["compound_path"]
                if identity_smiles:
                    seen_identity[identity_smiles] = row["compound_path"]
            deduped.append(row)

        return deduped

    def cluster_rows(self, rows: Sequence[Dict[str, str]]) -> List[Dict[str, str]]:
        active_rows = [row for row in rows if is_library_row(row)]
        fps = []
        for row in active_rows:
            mol = Chem.MolFromSmiles(row["identity_smiles"] or row["canonical_smiles"])
            if mol is None:
                fps.append(None)
                continue
            fps.append(MORGAN_GENERATOR.GetFingerprint(mol))

        valid_indices = [idx for idx, fp in enumerate(fps) if fp is not None]
        if len(valid_indices) <= 1:
            for idx in valid_indices:
                active_rows[idx]["cluster_id"] = "cluster_1"
                active_rows[idx]["is_cluster_representative"] = "yes"
            return list(rows)

        dists = []
        valid_fps = [fps[idx] for idx in valid_indices]
        for i in range(1, len(valid_fps)):
            sims = DataStructs.BulkTanimotoSimilarity(valid_fps[i], valid_fps[:i])
            dists.extend([1 - sim for sim in sims])

        clusters = Butina.ClusterData(dists, len(valid_fps), 1 - self.tanimoto_cutoff, isDistData=True)
        for cluster_number, cluster in enumerate(clusters, start=1):
            for pos, fp_idx in enumerate(cluster):
                row_idx = valid_indices[fp_idx]
                active_rows[row_idx]["cluster_id"] = f"cluster_{cluster_number}"
                active_rows[row_idx]["is_cluster_representative"] = "yes" if pos == 0 else "no"

        return list(rows)

    def write_outputs(self, rows: Sequence[Dict[str, str]]) -> None:
        write_csv(self.layout.summary_csv, rows, summary_fieldnames())

        library_rows = [
            {field: row.get(field, "") for field in library_fieldnames()}
            for row in rows
            if is_library_row(row)
        ]
        write_csv(self.layout.library_csv, library_rows, library_fieldnames())

        cluster_rows = [
            {
                "resolved_label": row["resolved_label"],
                "cluster_id": row["cluster_id"],
                "is_cluster_representative": row["is_cluster_representative"],
                "identity_smiles": row["identity_smiles"],
                "pubchem_cid": row["pubchem_cid"],
            }
            for row in rows
            if row["cluster_id"]
        ]
        write_csv(
            self.layout.clusters_csv,
            cluster_rows,
            ["resolved_label", "cluster_id", "is_cluster_representative", "identity_smiles", "pubchem_cid"],
        )

        write_json_file(self.layout.stats_json, build_library_stats(rows))
        self.logger.info(f"Resumen actualizado: {self.layout.summary_csv}")
        self.logger.info(f"Biblioteca consolidada: {self.layout.library_csv}")

    def empty_row(self, request: LigandRequest) -> Dict[str, str]:
        return {
            "request_id": sanitize_identifier(f"{request.plant_source}_{request.query}" if request.plant_source else request.query),
            "query": request.query,
            "input_label": request.label,
            "resolved_label": request.label or request.query,
            "source": "",
            "pubchem_cid": "",
            "source_record_id": "",
            "source_url": "",
            "canonical_smiles": "",
            "isomeric_smiles": "",
            "identity_smiles": "",
            "inchikey": "",
            "iupac_name": "",
            "molecular_formula": "",
            "molecular_weight": "",
            "logp": "",
            "hba": "",
            "hbd": "",
            "rotatable_bonds": "",
            "tpsa": "",
            "ring_count": "",
            "heavy_atom_count": "",
            "fingerprint_density": "",
            "np_score_proxy": "",
            "synonyms": "",
            "compound_hash": "",
            "compound_path": "",
            "plant_source": request.plant_source,
            "plant_part": request.plant_part,
            "taxonomy_id": request.taxonomy_id,
            "region": request.region,
            "reported_activity": request.reported_activity,
            "evidence": request.evidence,
            "notes": request.notes,
            "duplicate_of": "",
            "cluster_id": "",
            "is_cluster_representative": "",
            "status": "",
            "filter_reason": "",
            "message": "",
            "updated_at": datetime.now().isoformat(timespec="seconds"),
        }


def build_layout(run_id: str) -> RunLayout:
    root = LIGANDS_DIR / f"v{run_id}"
    raw_dir = root / "raw"
    clean_dir = root / "clean"
    metadata_dir = root / "metadata"
    stats_dir = root / "stats"
    for path in [root, raw_dir, clean_dir, metadata_dir, stats_dir]:
        path.mkdir(parents=True, exist_ok=True)
    return RunLayout(
        run_id=run_id,
        root=root,
        raw_dir=raw_dir,
        clean_dir=clean_dir,
        metadata_dir=metadata_dir,
        stats_dir=stats_dir,
        summary_csv=root / "summary.csv",
        library_csv=root / "ligand_library.csv",
        clusters_csv=root / "clusters.csv",
        stats_json=stats_dir / "library_stats.json",
        index_json=root / "ligand_index.json",
    )


def setup_logging(verbose: bool, run_id: str) -> logging.Logger:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("LigandRepository")
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)
    if logger.handlers:
        return logger

    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    console_stream = sys.stdout
    if hasattr(sys.stdout, "buffer"):
        console_stream = io.TextIOWrapper(
            sys.stdout.buffer,
            encoding=getattr(sys.stdout, "encoding", None) or "utf-8",
            errors="backslashreplace",
            line_buffering=True,
        )
    console_handler = logging.StreamHandler(console_stream)
    console_handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    file_handler = logging.FileHandler(LOG_DIR / f"ligand_repository_{run_id}.log", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    return logger


def load_sources(sources_path: Path) -> List[BotanicalSource]:
    with open(sources_path, "r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    sources = []
    for item in data.get("sources", []):
        compounds = [
            BotanicalCompoundSpec(
                compound_name=str(comp.get("compound_name", "")).strip(),
                plant_part=str(comp.get("plant_part", "")).strip(),
                reported_activity=str(comp.get("reported_activity", "")).strip(),
                notes=str(comp.get("notes", "")).strip(),
                pubchem_cid=str(comp.get("pubchem_cid", "")).strip(),
            )
            for comp in item.get("compounds", [])
            if comp.get("compound_name")
        ]
        sources.append(
            BotanicalSource(
                species=str(item.get("species", "")).strip(),
                taxonomy_id=str(item.get("taxonomy_id", "")).strip(),
                region=str(item.get("region", "")).strip(),
                evidence=str(item.get("evidence", "")).strip(),
                compounds=compounds,
            )
        )
    return sources


def build_requests_from_sources(sources: Sequence[BotanicalSource]) -> List[LigandRequest]:
    requests_list: List[LigandRequest] = []
    for source in sources:
        for compound in source.compounds:
            requests_list.append(
                LigandRequest(
                    query=compound.compound_name,
                    label=compound.compound_name,
                    pubchem_cid=compound.pubchem_cid,
                    plant_source=source.species,
                    plant_part=compound.plant_part,
                    taxonomy_id=source.taxonomy_id,
                    region=source.region,
                    reported_activity=compound.reported_activity,
                    evidence=source.evidence,
                    notes=compound.notes,
                )
            )
    return requests_list


def build_requests_from_args(args: argparse.Namespace) -> List[LigandRequest]:
    requests_list: List[LigandRequest] = []
    sources_path = Path(args.sources)
    if sources_path.exists():
        requests_list.extend(build_requests_from_sources(load_sources(sources_path)))
    if args.query:
        for query in args.query:
            requests_list.append(LigandRequest(query=query, label=args.label or "", pubchem_cid=args.pubchem_cid or ""))
    return requests_list


def external_candidate_to_record(
    request: LigandRequest,
    candidate: Dict[str, object],
    source_name: str,
    source_record_id_keys: Sequence[str],
    source_url_template: str,
    smiles_keys: Sequence[str],
    name_keys: Sequence[str],
    synonym_keys: Sequence[str],
    formula_keys: Sequence[str],
    iupac_keys: Sequence[str],
    inchikey_keys: Sequence[str],
) -> Optional[LigandRecord]:
    preferred_name = first_nonempty(candidate, name_keys)
    exact_name_match = is_exact_name_match(preferred_name, request.query) or has_exact_synonym_match(candidate, synonym_keys, request.query)
    smiles = first_nonempty(candidate, smiles_keys)
    sugar_free_smiles = str(candidate.get("sugar_free_smiles", "") or "").strip()
    if exact_name_match and sugar_free_smiles:
        smiles = sugar_free_smiles
    if not smiles:
        return None

    canonical_smiles = canonicalize_smiles(smiles, keep_stereo=False)
    identity_smiles = canonicalize_smiles(smiles, keep_stereo=True)
    if not canonical_smiles or not identity_smiles:
        return None

    mol = Chem.MolFromSmiles(identity_smiles)
    if mol is None:
        return None

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None

    fingerprint = MORGAN_GENERATOR.GetFingerprint(mol)
    bit_string = fingerprint.ToBitString()
    on_bits = bit_string.count("1")
    source_record_id = first_nonempty(candidate, source_record_id_keys)
    source_url = source_url_template.format(record_id=source_record_id) if source_record_id else ""
    synonyms = normalize_synonyms(candidate, synonym_keys)
    inchikey = first_nonempty(candidate, inchikey_keys) or Chem.MolToInchiKey(mol)
    title = request.label or preferred_name or request.query
    molecular_formula = first_nonempty(candidate, formula_keys) or rdMolDescriptors.CalcMolFormula(mol)
    iupac_name = first_nonempty(candidate, iupac_keys)
    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    rotatable = int(Lipinski.NumRotatableBonds(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    ring_count = int(rdMolDescriptors.CalcNumRings(mol))
    heavy_atom_count = int(mol.GetNumHeavyAtoms())
    np_score_proxy = round((ring_count + hbd + hba) / max(heavy_atom_count, 1), 4)

    return LigandRecord(
        query=request.query,
        source=source_name,
        cid="",
        source_record_id=source_record_id,
        source_url=source_url,
        title=title,
        canonical_smiles=canonical_smiles,
        isomeric_smiles=smiles,
        identity_smiles=identity_smiles,
        inchikey=inchikey,
        iupac_name=iupac_name,
        molecular_formula=molecular_formula,
        molecular_weight=mw,
        synonyms=synonyms,
        plant_source=request.plant_source,
        plant_part=request.plant_part,
        taxonomy_id=request.taxonomy_id,
        region=request.region,
        reported_activity=request.reported_activity,
        evidence=request.evidence,
        notes=request.notes,
        logp=logp,
        hba=hba,
        hbd=hbd,
        rotatable_bonds=rotatable,
        tpsa=tpsa,
        ring_count=ring_count,
        heavy_atom_count=heavy_atom_count,
        valid_rdkit=True,
        fingerprint_bits=bit_string,
        fingerprint_density=on_bits / 2048.0,
        np_score_proxy=np_score_proxy,
    )


def compound_to_record(request: LigandRequest, compound: pcp.Compound) -> Optional[LigandRecord]:
    smiles = getattr(compound, "smiles", "") or ""
    connectivity_smiles = getattr(compound, "connectivity_smiles", "") or ""
    canonical_smiles = connectivity_smiles or canonicalize_smiles(smiles, keep_stereo=False)
    identity_smiles = canonicalize_smiles(smiles or canonical_smiles, keep_stereo=True)
    if not canonical_smiles or not identity_smiles:
        return None

    mol = Chem.MolFromSmiles(identity_smiles)
    if mol is None:
        return None

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None

    fingerprint = MORGAN_GENERATOR.GetFingerprint(mol)
    bit_string = fingerprint.ToBitString()
    on_bits = bit_string.count("1")

    synonyms = ""
    try:
        syns = getattr(compound, "synonyms", None) or []
        synonyms = " | ".join(syns[:10])
    except Exception:
        synonyms = ""

    inchikey = getattr(compound, "inchikey", "") or Chem.MolToInchiKey(mol)
    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    rotatable = int(Lipinski.NumRotatableBonds(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    ring_count = int(rdMolDescriptors.CalcNumRings(mol))
    heavy_atom_count = int(mol.GetNumHeavyAtoms())
    np_score_proxy = round((ring_count + hbd + hba) / max(heavy_atom_count, 1), 4)

    return LigandRecord(
        query=request.query,
        source="PubChem",
        cid=str(getattr(compound, "cid", "") or ""),
        source_record_id=str(getattr(compound, "cid", "") or ""),
        source_url=f"https://pubchem.ncbi.nlm.nih.gov/compound/{getattr(compound, 'cid', '')}" if getattr(compound, "cid", "") else "",
        title=request.label or request.query,
        canonical_smiles=canonical_smiles,
        isomeric_smiles=smiles or canonical_smiles,
        identity_smiles=identity_smiles,
        inchikey=inchikey,
        iupac_name=str(getattr(compound, "iupac_name", "") or ""),
        molecular_formula=str(getattr(compound, "molecular_formula", "") or ""),
        molecular_weight=mw,
        synonyms=synonyms,
        plant_source=request.plant_source,
        plant_part=request.plant_part,
        taxonomy_id=request.taxonomy_id,
        region=request.region,
        reported_activity=request.reported_activity,
        evidence=request.evidence,
        notes=request.notes,
        logp=logp,
        hba=hba,
        hbd=hbd,
        rotatable_bonds=rotatable,
        tpsa=tpsa,
        ring_count=ring_count,
        heavy_atom_count=heavy_atom_count,
        valid_rdkit=True,
        fingerprint_bits=bit_string,
        fingerprint_density=on_bits / 2048.0,
        np_score_proxy=np_score_proxy,
    )


def evaluate_soft_filters(record: LigandRecord) -> Tuple[bool, str]:
    reasons = []
    if record.molecular_weight < DEFAULT_MIN_MW or record.molecular_weight > DEFAULT_MAX_MW:
        reasons.append("mw_out_of_range")
    if record.logp < DEFAULT_MIN_LOGP or record.logp > DEFAULT_MAX_LOGP:
        reasons.append("logp_out_of_range")
    if record.hba > DEFAULT_MAX_HBA:
        reasons.append("hba_too_high")
    if record.hbd > DEFAULT_MAX_HBD:
        reasons.append("hbd_too_high")
    if record.heavy_atom_count < 8:
        reasons.append("too_small")
    if reasons:
        return False, "|".join(reasons)
    return True, ""


def is_library_row(row: Dict[str, str]) -> bool:
    return row.get("status") == "stored"


def build_library_stats(rows: Sequence[Dict[str, str]]) -> Dict[str, object]:
    kept = [row for row in rows if is_library_row(row)]
    mw_values = [float(row["molecular_weight"]) for row in kept if row["molecular_weight"]]
    logp_values = [float(row["logp"]) for row in kept if row["logp"]]
    status_counts: Dict[str, int] = {}
    for row in rows:
        status_counts[row["status"]] = status_counts.get(row["status"], 0) + 1
    return {
        "run_generated_at": datetime.now().isoformat(timespec="seconds"),
        "total_rows": len(rows),
        "kept_rows": len(kept),
        "status_counts": status_counts,
        "mw": describe_numeric(mw_values),
        "logp": describe_numeric(logp_values),
        "unique_species": sorted({row["plant_source"] for row in kept if row["plant_source"]}),
        "cluster_count": len({row["cluster_id"] for row in kept if row["cluster_id"]}),
    }


def describe_numeric(values: Sequence[float]) -> Dict[str, float]:
    if not values:
        return {"count": 0, "min": 0.0, "max": 0.0, "mean": 0.0}
    return {
        "count": len(values),
        "min": min(values),
        "max": max(values),
        "mean": sum(values) / len(values),
    }


def first_nonempty(payload: Dict[str, object], keys: Sequence[str]) -> str:
    for key in keys:
        value = payload.get(key)
        if isinstance(value, str) and value.strip():
            return value.strip()
        if isinstance(value, (int, float)):
            return str(value)
    return ""


def normalize_synonyms(payload: Dict[str, object], keys: Sequence[str]) -> str:
    for key in keys:
        value = payload.get(key)
        if isinstance(value, str) and value.strip():
            return value.strip()
        if isinstance(value, list):
            flat = [str(item).strip() for item in value if str(item).strip()]
            if flat:
                return " | ".join(flat[:10])
    return ""


def parse_npass_search_results(page_html: str) -> List[Dict[str, object]]:
    if not page_html:
        return []
    pattern = re.compile(
        r'compound\.php\?compoundID=(NPC\d+)".*?</a></td>\s*<td>\s*([^<]+?)\s*</td>\s*<td>\s*([^<]+?)\s*</td>',
        flags=re.I | re.S,
    )
    results: List[Dict[str, object]] = []
    for npass_id, common_name, formula in pattern.findall(page_html):
        results.append(
            {
                "npass_id": html.unescape(npass_id.strip()),
                "common_name": html.unescape(common_name.strip()),
                "molecular_formula": html.unescape(formula.strip()),
            }
        )
    return results


def parse_npass_detail(page_html: str, npass_id: str) -> Dict[str, object]:
    details: Dict[str, object] = {"npass_id": npass_id}
    fields = {
        "Common Name": "common_name",
        "IUPAC Name": "iupac_name",
        "Synonyms": "synonyms",
        "Molecular Formula": "molecular_formula",
        "Standard InCHIKey": "inchikey",
        "Canonical SMILES": "canonical_smiles",
    }
    for label, target_key in fields.items():
        match = re.search(
            rf"<tr><td[^>]*><b>{re.escape(label)}:\s*&nbsp;</b></td><td[^>]*>(.*?)</td></tr>",
            page_html,
            flags=re.I | re.S,
        )
        if match:
            value = strip_html(match.group(1))
            if value:
                details[target_key] = value
    return details


def strip_html(text: str) -> str:
    without_tags = re.sub(r"<[^>]+>", " ", text)
    return " ".join(html.unescape(without_tags).split())


def score_external_candidate(candidate: Dict[str, object], query: str) -> int:
    query_norm = normalize_name(query)
    if not query_norm:
        return 0

    exact_names = 0
    partial_names = 0
    for key in ("traditional_name", "name", "common_name", "compound_name", "title"):
        value = candidate.get(key)
        if isinstance(value, str) and value.strip():
            value_norm = normalize_name(value)
            if value_norm == query_norm:
                exact_names += 1
            elif query_norm in value_norm or value_norm in query_norm:
                partial_names += 1

    synonym_hit = 0
    for synonym in extract_synonym_values(candidate):
        synonym_norm = normalize_name(synonym)
        if synonym_norm == query_norm:
            synonym_hit = 1
            break

    score = 0
    if exact_names:
        score += 100
    elif synonym_hit:
        score += 95
    elif partial_names:
        score += 50

    if candidate.get("sugar_free_smiles"):
        score += 5
    if candidate.get("smiles") or candidate.get("smiles2D") or candidate.get("canonical_smiles"):
        score += 5
    return score


def normalize_name(text: str) -> str:
    lowered = (text or "").strip().lower()
    normalized = "".join(ch if ch.isalnum() else " " for ch in lowered)
    return " ".join(normalized.split())


def extract_synonym_values(candidate: Dict[str, object]) -> List[str]:
    values: List[str] = []
    for key in ("synonyms", "all_synonyms"):
        value = candidate.get(key)
        if isinstance(value, list):
            values.extend(str(item).strip() for item in value if str(item).strip())
        elif isinstance(value, str) and value.strip():
            chunks = [part.strip() for part in value.replace("|", ";").split(";")]
            values.extend(chunk for chunk in chunks if chunk)
    return values


def is_exact_name_match(candidate_name: str, query: str) -> bool:
    return normalize_name(candidate_name) == normalize_name(query)


def has_exact_synonym_match(candidate: Dict[str, object], synonym_keys: Sequence[str], query: str) -> bool:
    query_norm = normalize_name(query)
    for key in synonym_keys:
        value = candidate.get(key)
        if isinstance(value, list):
            for item in value:
                if normalize_name(str(item)) == query_norm:
                    return True
        elif isinstance(value, str):
            for part in value.replace("|", ";").split(";"):
                if normalize_name(part) == query_norm:
                    return True
    return False


def canonicalize_smiles(smiles: str, keep_stereo: bool) -> str:
    smiles = (smiles or "").strip()
    if not smiles:
        return ""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return ""
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=keep_stereo)
    except Exception:
        return ""


def sanitize_filename(text: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in text.strip())
    while "__" in cleaned:
        cleaned = cleaned.replace("__", "_")
    return cleaned.strip("._") or "ligand"


def sanitize_identifier(text: str) -> str:
    return sanitize_filename(text).lower()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def unique_path(path: Path) -> Path:
    if not path.exists():
        return path
    for index in range(2, 10000):
        candidate = path.with_name(f"{path.stem}_{index}{path.suffix}")
        if not candidate.exists():
            return candidate
    raise RuntimeError(f"No se pudo generar nombre unico para {path}")


def write_json_file(path: Path, payload: Dict) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def write_csv(path: Path, rows: Sequence[Dict[str, str]], fieldnames: Sequence[str]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def summary_fieldnames() -> List[str]:
    return [
        "request_id", "query", "input_label", "resolved_label", "source", "pubchem_cid", "source_record_id", "source_url",
        "canonical_smiles", "isomeric_smiles", "identity_smiles", "inchikey", "iupac_name",
        "molecular_formula", "molecular_weight", "logp", "hba", "hbd", "rotatable_bonds",
        "tpsa", "ring_count", "heavy_atom_count", "fingerprint_density", "np_score_proxy",
        "synonyms", "compound_hash", "compound_path", "plant_source", "plant_part", "taxonomy_id",
        "region", "reported_activity", "evidence", "notes", "duplicate_of", "cluster_id",
        "is_cluster_representative", "status", "filter_reason", "message", "updated_at",
    ]


def library_fieldnames() -> List[str]:
    return [
        "resolved_label", "source", "pubchem_cid", "source_record_id", "source_url", "canonical_smiles", "isomeric_smiles", "identity_smiles",
        "inchikey", "iupac_name", "molecular_formula", "molecular_weight", "logp", "hba", "hbd",
        "rotatable_bonds", "tpsa", "ring_count", "heavy_atom_count", "fingerprint_density",
        "np_score_proxy", "plant_source", "plant_part", "taxonomy_id", "region", "reported_activity",
        "evidence", "cluster_id", "is_cluster_representative", "compound_path",
    ]


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Repositorio refinado de ligandos botánicos")
    parser.add_argument("--sources", default=str(DEFAULT_SOURCES_PATH), help="YAML curado de especies y compuestos")
    parser.add_argument("--query", action="append", help="Consulta puntual de compuesto")
    parser.add_argument("--label", help="Etiqueta para consulta puntual")
    parser.add_argument("--pubchem-cid", help="CID forzado para consulta puntual")
    parser.add_argument(
        "--source-priority",
        default=",".join(DEFAULT_SOURCE_PRIORITY),
        help="Prioridad de fuentes separadas por coma. Ejemplo: pubchem,lotus,coconut,npass",
    )
    parser.add_argument("--delay-seconds", type=float, default=DEFAULT_DELAY)
    parser.add_argument("--max-retries", type=int, default=DEFAULT_MAX_RETRIES)
    parser.add_argument("--tanimoto-cutoff", type=float, default=DEFAULT_TANIMOTO_CUTOFF)
    parser.add_argument("--run-id", help="Sobrescribe el identificador de versión YYYYMMDD")
    parser.add_argument("--verbose", action="store_true")
    return parser


def print_run_summary(rows: Sequence[Dict[str, str]], layout: RunLayout) -> None:
    status_counts: Dict[str, int] = {}
    for row in rows:
        status_counts[row["status"]] = status_counts.get(row["status"], 0) + 1
    print("=" * 80)
    print("RESUMEN REFINADO DE LIGANDOS")
    print("=" * 80)
    print(f"Run ID: {layout.run_id}")
    print(f"Filas procesadas: {len(rows)}")
    for status, count in sorted(status_counts.items()):
        print(f"{status}: {count}")
    print(f"Root versionado: {layout.root}")
    print(f"Summary CSV: {layout.summary_csv}")
    print(f"Library CSV: {layout.library_csv}")
    print(f"Stats JSON: {layout.stats_json}")
    print("=" * 80)


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()
    run_id = args.run_id or datetime.now().strftime("%Y%m%d")
    layout = build_layout(run_id)
    logger = setup_logging(args.verbose, run_id)

    requests_list = build_requests_from_args(args)
    if not requests_list:
        parser.error("No se encontraron compuestos en el YAML ni en argumentos directos")

    try:
        repository = LigandRepository(
            logger=logger,
            layout=layout,
            delay_seconds=args.delay_seconds,
            max_retries=args.max_retries,
            tanimoto_cutoff=args.tanimoto_cutoff,
            source_priority=[item.strip() for item in args.source_priority.split(",") if item.strip()],
        )
    except RuntimeError as exc:
        parser.error(str(exc))
    rows = repository.process_requests(requests_list)
    print_run_summary(rows, layout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
