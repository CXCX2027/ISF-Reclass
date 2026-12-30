#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ISF-ReClass: detect likely in-source fragmentation candidate nodes in GNPS FBMN + IIMN/IIN data.

ISF-ReClass does not alter spectra. It links lower-m/z feature nodes to likely
parent nodes using co-elution, neutral-loss mass gaps, abundance behavior,
MS/MS similarity, FBMN spectral-network edges, and optional IIMN/IIN ion-identity relationships.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import re
import sys
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
from xml.etree import ElementTree as ET


ID_ALIASES = {
    "featureid",
    "feature id",
    "feature_id",
    "clusterid",
    "cluster id",
    "cluster_id",
    "cluster index",
    "clusterindex",
    "row id",
    "row_id",
    "id",
    "scan",
    "scans",
    "node",
    "node id",
    "node_id",
    "shared name",
    "name",
    "label",
}

MZ_ALIASES = {
    "mz",
    "m z",
    "m/z",
    "row m/z",
    "row mz",
    "precursor mz",
    "precursormz",
    "parent mass",
    "parentmass",
    "precursor mass",
    "precursormass",
    "ion mz",
    "ion_mz",
    "mass",
}

RT_ALIASES = {
    "rt",
    "retention time",
    "retention_time",
    "row retention time",
    "rtinseconds",
    "rt in seconds",
    "retention time sec",
    "retention time min",
    "rt min",
    "rt sec",
    "rtmean",
    "rt mean",
    "retention time mean",
}

ION_MODE_ALIASES = {
    "ionmode",
    "ion mode",
    "ion_mode",
    "polarity",
    "polarity mode",
    "mode",
}

NODE1_ALIASES = {
    "clusterid1",
    "cluster id 1",
    "node1",
    "node 1",
    "source",
    "source name",
    "source node",
    "from",
    "id1",
}

NODE2_ALIASES = {
    "clusterid2",
    "cluster id 2",
    "node2",
    "node 2",
    "target",
    "target name",
    "target node",
    "to",
    "id2",
}

EDGE_SCORE_ALIASES = {
    "cosine",
    "edge score",
    "edgescore",
    "score",
    "msms score",
    "similarity",
}

EDGE_DELTA_ALIASES = {
    "deltamz",
    "delta mz",
    "delta_mz",
    "mass difference",
    "mass_difference",
}

EDGE_ANNOTATION_ALIASES = {
    "annotation",
    "edge annotation",
    "edge_annotation",
    "relationship",
    "ion identity",
    "ion_identity",
    "adduct",
    "neutral loss",
}

EDGE_NAME_ALIASES = {
    "name",
    "shared name",
    "edge name",
}

METADATA_HINTS = (
    "annotation",
    "compound",
    "library",
    "smiles",
    "inchi",
    "inchikey",
    "adduct",
    "charge",
    "formula",
    "component",
    "score",
    "cosine",
    "mz error",
    "rt error",
    "quality",
    "group",
    "class",
    "kingdom",
    "superclass",
    "pathway",
    "number of",
    "spectra",
    "precursor",
    "neutral mass",
    "parent mass",
)

PARENT_ANNOTATION_PRIORITY = (
    "compound name",
    "compound_name",
    "compound",
    "metabolite name",
    "metabolite",
    "candidate annotation",
    "feature annotation",
    "annotation",
    "library compound name",
    "library name",
    "libraryname",
    "gnps library match",
    "compound_name_adduct",
)


DEFAULT_LOSSES = [
    ("H2O", 18.010565, "small neutral loss"),
    ("NH3", 17.026549, "small neutral loss"),
    ("CO", 27.994915, "small neutral loss"),
    ("CH2O", 30.010565, "small neutral loss"),
    ("H2S", 33.987721, "small neutral loss"),
    ("CO2", 43.989829, "small neutral loss"),
    ("C2H2O", 42.010565, "small neutral loss"),
    ("C2H4O", 44.026215, "small neutral loss"),
    ("SO3", 79.956815, "sulfate-related"),
    ("H3PO4", 97.976896, "phosphate-related"),
    ("C5H8O4 pentose", 132.042259, "glycoside"),
    ("C6H10O4 deoxyhexose", 146.057909, "glycoside"),
    ("C6H10O5 hexose", 162.052824, "glycoside"),
    ("C6H8O6 glucuronic acid", 176.032088, "glycoside"),
    ("C7H12O5 methylpentose", 176.068474, "glycoside"),
    ("C8H14O6 acetylhexose", 204.063389, "glycoside"),
    ("C11H18O9 disaccharide fragment", 294.095082, "glycoside"),
    ("C12H20O10 disaccharide", 324.105647, "glycoside"),
]


@dataclass
class Spectrum:
    feature_id: str
    precursor_mz: Optional[float]
    rt_sec: Optional[float]
    peaks: List[Tuple[float, float]]
    params: Dict[str, str] = field(default_factory=dict)

    @property
    def tic(self) -> float:
        return sum(intensity for _, intensity in self.peaks if intensity > 0)


@dataclass
class Feature:
    feature_id: str
    mz: float
    rt_sec: Optional[float]
    areas: List[float]
    total_area: float
    metadata: Dict[str, str] = field(default_factory=dict)
    spectrum: Optional[Spectrum] = None


@dataclass
class LossRule:
    name: str
    mass: float
    category: str = ""


@dataclass
class LossMatch:
    name: str
    mass: float
    error_da: float
    error_ppm: float
    category: str


@dataclass
class Edge:
    node_a: str
    node_b: str
    score: Optional[float] = None
    delta_mz: Optional[float] = None
    annotation: str = ""


@dataclass
class SimilarityResult:
    cosine: Optional[float] = None
    child_peak_coverage: Optional[float] = None
    matched_peaks: int = 0

    @property
    def evidence_value(self) -> Optional[float]:
        values = [
            value
            for value in (self.cosine, self.child_peak_coverage)
            if value is not None and math.isfinite(value)
        ]
        if not values:
            return None
        return max(values)


@dataclass
class CandidateResult:
    parent_id: str
    fragment_id: str
    parent_compound_annotation: str
    parent_mz: float
    fragment_mz: float
    mass_diff_da: float
    loss_match: Optional[LossMatch]
    parent_rt_sec: Optional[float]
    fragment_rt_sec: Optional[float]
    rt_diff_sec: Optional[float]
    parent_area_total: float
    fragment_area_total: float
    area_ratio: Optional[float]
    area_pearson_r: Optional[float]
    msms: SimilarityResult
    fbmn_edge: Optional[Edge]
    iimn_edge: Optional[Edge]
    cytoscape_edge: Optional[Edge]
    score: float
    confidence: str
    evidence: List[str]
    categories: List[str]
    suggested_action: str

    @property
    def possible_source_parent_node(self) -> str:
        return self.parent_id

    @property
    def neutral_loss_type(self) -> str:
        if self.loss_match is None:
            return ""
        if self.loss_match.category:
            return f"{self.loss_match.name} / {self.loss_match.category}"
        return self.loss_match.name

    @property
    def annotation_correction_note(self) -> str:
        return (
            f"节点 {self.fragment_id} 可能是节点 {self.parent_id} 的源内裂解产物，"
            f"因此 {self.fragment_id} 不建议作为独立化合物重复鉴定，"
            f"而应作为 {self.parent_id} 的辅助结构鉴定信息。"
        )

    def to_row(self) -> Dict[str, str]:
        loss_name = self.loss_match.name if self.loss_match else ""
        loss_error_da = format_optional(self.loss_match.error_da, 6) if self.loss_match else ""
        loss_error_ppm = format_optional(self.loss_match.error_ppm, 2) if self.loss_match else ""
        evidence_text = "; ".join(self.evidence)
        return {
            "fragment_id": self.fragment_id,
            "parent_id": self.parent_id,
            "可能来源母体节点": self.possible_source_parent_node,
            "annotation_correction_note": self.annotation_correction_note,
            "parent_mz": f"{self.parent_mz:.6f}",
            "fragment_mz": f"{self.fragment_mz:.6f}",
            "mass_diff_da": f"{self.mass_diff_da:.6f}",
            "matched_neutral_loss": loss_name,
            "neutral_loss_type": self.neutral_loss_type,
            "loss_error_da": loss_error_da,
            "loss_error_ppm": loss_error_ppm,
            "parent_rt_sec": format_optional(self.parent_rt_sec, 3),
            "fragment_rt_sec": format_optional(self.fragment_rt_sec, 3),
            "rt_diff_sec": format_optional(self.rt_diff_sec, 3),
            "parent_area_total": format_optional(self.parent_area_total, 3),
            "fragment_area_total": format_optional(self.fragment_area_total, 3),
            "fragment_parent_area_ratio": format_optional(self.area_ratio, 4),
            "area_pearson_r": format_optional(self.area_pearson_r, 4),
            "msms_cosine": format_optional(self.msms.cosine, 4),
            "msms_child_peak_coverage": format_optional(self.msms.child_peak_coverage, 4),
            "msms_matched_peaks": str(self.msms.matched_peaks),
            "fbmn_edge_score": format_optional(self.fbmn_edge.score, 4) if self.fbmn_edge else "",
            "iimn_connected": "yes" if self.iimn_edge else "no",
            "iimn_annotation": self.iimn_edge.annotation if self.iimn_edge else "",
            "cytoscape_network_connected": "yes" if self.cytoscape_edge else "no",
            "cytoscape_network_annotation": self.cytoscape_edge.annotation if self.cytoscape_edge else "",
            "score": f"{self.score:.1f}",
            "evidence_count": str(len(self.categories)),
            "judgement_basis": evidence_text,
            "confidence": self.confidence,
            "suggested_action": self.suggested_action,
            "evidence": evidence_text,
        }


class EdgeStore:
    def __init__(self) -> None:
        self._edges: Dict[Tuple[str, str], Edge] = {}

    @staticmethod
    def key(a: str, b: str) -> Tuple[str, str]:
        return tuple(sorted((clean_id(a), clean_id(b))))

    def add(self, edge: Edge) -> None:
        key = self.key(edge.node_a, edge.node_b)
        current = self._edges.get(key)
        if current is None:
            self._edges[key] = edge
            return
        current_score = current.score if current.score is not None else -math.inf
        new_score = edge.score if edge.score is not None else -math.inf
        if new_score >= current_score:
            self._edges[key] = edge

    def get(self, a: str, b: str) -> Optional[Edge]:
        return self._edges.get(self.key(a, b))

    def __len__(self) -> int:
        return len(self._edges)

    def values(self) -> List[Edge]:
        return list(self._edges.values())


def normalize_header(value: str) -> str:
    value = value.strip().lower()
    value = value.replace("_", " ")
    value = value.replace("-", " ")
    value = value.replace("/", " ")
    value = re.sub(r"[^\w\s]+", " ", value)
    value = re.sub(r"\s+", " ", value).strip()
    return value


def clean_annotation_value(value: object) -> str:
    text = str(value or "").strip()
    text = re.sub(r"\s+", " ", text)
    if not text:
        return ""
    if text.lower() in {
        "na",
        "n/a",
        "nan",
        "null",
        "none",
        "unknown",
        "no match",
        "no matches",
        "unidentified",
        "0",
    }:
        return ""
    return text


def normalize_ion_mode(value: object) -> str:
    text = str(value or "").strip().lower()
    if not text:
        return ""
    compact = re.sub(r"[^a-z0-9+\-]+", "", text)
    if compact in {"positive", "pos", "esi+", "apci+", "positiveion", "positiveionmode"}:
        return "positive"
    if compact in {"negative", "neg", "esi-", "apci-", "negativeion", "negativeionmode"}:
        return "negative"
    if re.search(r"\b(pos|positive)\b", text):
        return "positive"
    if re.search(r"\b(neg|negative)\b", text):
        return "negative"
    adduct_text = text.replace("[", "").replace("]", "").replace(" ", "")
    if re.search(r"m(\+h|\+na|\+k|\+nh4)", adduct_text):
        return "positive"
    if re.search(r"m(-h|\+cl|\+fa-h|\+hcoo|\+ch3coo)", adduct_text):
        return "negative"
    if re.search(r"\d+\+$", compact) or compact.endswith("+"):
        return "positive"
    if re.search(r"\d+-$", compact) or compact.endswith("-"):
        return "negative"
    return ""


def infer_ion_mode_from_text(value: object) -> str:
    text = str(value or "").lower()
    if not text:
        return ""
    normalized = normalize_ion_mode(text)
    if normalized:
        return normalized
    path_tokens = re.split(r"[^a-z0-9+\-]+", text)
    token_set = {token for token in path_tokens if token}
    if token_set.intersection({"pos", "positive", "esi+", "positiveion", "positive-mode"}):
        return "positive"
    if token_set.intersection({"neg", "negative", "esi-", "negativeion", "negative-mode"}):
        return "negative"
    return ""


def summarize_ion_modes(modes: Iterable[str]) -> str:
    clean_modes = {mode for mode in modes if mode in {"positive", "negative"}}
    if clean_modes == {"positive", "negative"}:
        return "both"
    if clean_modes == {"positive"}:
        return "positive"
    if clean_modes == {"negative"}:
        return "negative"
    return "unknown"


def infer_parent_compound_annotation(feature: Feature) -> str:
    normalized_priority = [normalize_header(item) for item in PARENT_ANNOTATION_PRIORITY]
    metadata_by_normalized_header = {
        normalize_header(header): value for header, value in feature.metadata.items()
    }

    for header in normalized_priority:
        value = clean_annotation_value(metadata_by_normalized_header.get(header, ""))
        if value:
            return value

    for header, value in feature.metadata.items():
        normalized = normalize_header(header)
        if any(
            token in normalized
            for token in ("compound", "metabolite", "annotation", "library name")
        ):
            cleaned = clean_annotation_value(value)
            if cleaned:
                return cleaned

    return "未提供母体化合物注释"


def markdown_cell(value: object) -> str:
    text = str(value or "")
    text = text.replace("|", "\\|")
    text = text.replace("\r", " ").replace("\n", " ")
    return text


def alias_forms(values: Iterable[str]) -> set:
    forms = set()
    for value in values:
        forms.add(normalize_header(value))
        forms.add(re.sub(r"\W+", "", value.lower()))
    return forms


ID_ALIAS_FORMS = alias_forms(ID_ALIASES)
MZ_ALIAS_FORMS = alias_forms(MZ_ALIASES)
RT_ALIAS_FORMS = alias_forms(RT_ALIASES)
ION_MODE_ALIAS_FORMS = alias_forms(ION_MODE_ALIASES)
NODE1_ALIAS_FORMS = alias_forms(NODE1_ALIASES)
NODE2_ALIAS_FORMS = alias_forms(NODE2_ALIASES)
EDGE_SCORE_ALIAS_FORMS = alias_forms(EDGE_SCORE_ALIASES)
EDGE_DELTA_ALIAS_FORMS = alias_forms(EDGE_DELTA_ALIASES)
EDGE_ANNOTATION_ALIAS_FORMS = alias_forms(EDGE_ANNOTATION_ALIASES)
EDGE_NAME_ALIAS_FORMS = alias_forms(EDGE_NAME_ALIASES)


def compact_header(value: str) -> str:
    return re.sub(r"\W+", "", value.strip().lower())


def header_matches(header: str, alias_set: set) -> bool:
    return normalize_header(header) in alias_set or compact_header(header) in alias_set


def find_column(
    headers: Sequence[str], alias_set: set, explicit: Optional[str] = None
) -> Optional[str]:
    if explicit:
        for header in headers:
            if header == explicit or header.strip().lower() == explicit.strip().lower():
                return header
        raise ValueError(f"Column '{explicit}' was requested but not found.")
    for header in headers:
        if header_matches(header, alias_set):
            return header
    return None


def clean_id(value: object) -> str:
    text = str(value).strip().strip('"').strip("'")
    if not text:
        return text
    first = text.split(";")[0].split(",")[0].strip()
    if re.fullmatch(r"\d+\.0+", first):
        return str(int(float(first)))
    return first


def clean_cytoscape_node_id(value: object) -> str:
    text = clean_id(value)
    if not text:
        return ""
    patterns = [
        r"^(?:feature|cluster|scan|node)[ _:-]*([A-Za-z0-9_.-]+)$",
        r"(?:FEATURE_ID|FEATUREID|CLUSTERID|CLUSTER_ID|SCANS|SCAN|shared name|name)\s*[=:]\s*([A-Za-z0-9_.-]+)",
    ]
    for pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            return clean_id(match.group(1))
    return text


def parse_cytoscape_edge_name(value: object) -> Optional[Tuple[str, str]]:
    text = str(value or "").strip()
    if not text:
        return None
    patterns = [
        r"^(.+?)\s+\([^)]+\)\s+(.+)$",
        r"^(.+?)\s+[-=]+>\s+(.+)$",
        r"^(.+?)\s+--\s+(.+)$",
    ]
    for pattern in patterns:
        match = re.match(pattern, text)
        if not match:
            continue
        node_a = clean_cytoscape_node_id(match.group(1))
        node_b = clean_cytoscape_node_id(match.group(2))
        if node_a and node_b and node_a != node_b:
            return node_a, node_b
    return None


def xml_local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1] if "}" in tag else tag


def xml_children(element: ET.Element, local_name: str) -> List[ET.Element]:
    return [child for child in list(element) if xml_local_name(child.tag) == local_name]


def value_by_alias(data: Dict[str, str], alias_set: set) -> str:
    for key, value in data.items():
        if header_matches(key, alias_set):
            cleaned = str(value or "").strip()
            if cleaned:
                return cleaned
    return ""


def first_node_label(data: Dict[str, str], fallback: str) -> str:
    for aliases in (
        ID_ALIAS_FORMS,
        alias_forms({"shared name", "name", "label", "canonical name"}),
    ):
        value = value_by_alias(data, aliases)
        if value:
            return clean_cytoscape_node_id(value)
    return clean_cytoscape_node_id(fallback)


def parse_float(value: object) -> Optional[float]:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        if math.isfinite(float(value)):
            return float(value)
        return None
    text = str(value).strip()
    if not text:
        return None
    text = text.replace(",", "")
    lower = text.lower()
    if lower in {"na", "nan", "null", "none", "inf", "-inf"}:
        return None
    match = re.search(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", text)
    if not match:
        return None
    try:
        number = float(match.group(0))
    except ValueError:
        return None
    if not math.isfinite(number):
        return None
    return number


def format_optional(value: Optional[float], digits: int = 3) -> str:
    if value is None or not math.isfinite(value):
        return ""
    return f"{value:.{digits}f}"


def guess_delimiter(path: Path) -> str:
    sample = path.read_text(encoding="utf-8-sig", errors="replace")[:4096]
    if sample.count("\t") > sample.count(","):
        return "\t"
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        return dialect.delimiter
    except csv.Error:
        return ","


def read_table(path: Path) -> Tuple[List[str], List[Dict[str, str]], str]:
    delimiter = guess_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError(f"No header row found in {path}")
        rows = [dict(row) for row in reader]
    return list(reader.fieldnames), rows, delimiter


def convert_rt_to_seconds(
    value: Optional[float], unit: str, column_name: Optional[str], auto_scale: str
) -> Optional[float]:
    if value is None:
        return None
    normalized_column = normalize_header(column_name or "")
    selected = unit
    if unit == "auto":
        if "sec" in normalized_column or "second" in normalized_column:
            selected = "sec"
        elif "min" in normalized_column:
            selected = "min"
        else:
            selected = auto_scale
    if selected == "min":
        return value * 60.0
    return value


def detect_auto_rt_scale(rt_values: Sequence[float]) -> str:
    if not rt_values:
        return "min"
    max_rt = max(rt_values)
    median_rt = sorted(rt_values)[len(rt_values) // 2]
    if max_rt > 80 or median_rt > 30:
        return "sec"
    return "min"


def detect_area_columns(
    headers: Sequence[str],
    rows: Sequence[Dict[str, str]],
    id_col: str,
    mz_col: str,
    rt_col: Optional[str],
    explicit: Optional[str],
) -> List[str]:
    if explicit:
        requested = [item.strip() for item in explicit.split(",") if item.strip()]
        missing = [column for column in requested if column not in headers]
        if missing:
            raise ValueError(f"Requested area columns not found: {', '.join(missing)}")
        return requested

    reserved = {id_col, mz_col}
    if rt_col:
        reserved.add(rt_col)
    numeric_columns: List[str] = []
    area_like_columns: List[str] = []

    for header in headers:
        if header in reserved:
            continue
        normalized = normalize_header(header)
        if any(hint in normalized for hint in METADATA_HINTS):
            if not any(term in normalized for term in ("area", "height", "abundance", "intensity")):
                continue
        values = [parse_float(row.get(header, "")) for row in rows]
        numeric_count = sum(value is not None for value in values)
        if numeric_count == 0:
            continue
        numeric_columns.append(header)
        if any(term in normalized for term in ("area", "height", "abundance", "intensity")):
            area_like_columns.append(header)

    return area_like_columns or numeric_columns


def parse_mgf(path: Optional[Path]) -> Dict[str, Spectrum]:
    if path is None:
        return {}
    spectra: Dict[str, Spectrum] = {}
    params: Dict[str, str] = {}
    peaks: List[Tuple[float, float]] = []
    in_block = False
    fallback_index = 0

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            upper = line.upper()
            if upper == "BEGIN IONS":
                in_block = True
                params = {}
                peaks = []
                continue
            if upper == "END IONS":
                if in_block:
                    fallback_index += 1
                    spectrum = build_spectrum(params, peaks, fallback_index)
                    current = spectra.get(spectrum.feature_id)
                    if current is None or spectrum.tic > current.tic:
                        spectra[spectrum.feature_id] = spectrum
                in_block = False
                continue
            if not in_block:
                continue
            if "=" in line:
                key, value = line.split("=", 1)
                params[key.strip().upper()] = value.strip()
                continue
            fields = line.split()
            if len(fields) >= 2:
                mz = parse_float(fields[0])
                intensity = parse_float(fields[1])
                if mz is not None and intensity is not None and intensity > 0:
                    peaks.append((mz, intensity))

    return spectra


def build_spectrum(
    params: Dict[str, str], peaks: List[Tuple[float, float]], fallback_index: int
) -> Spectrum:
    feature_id = extract_feature_id(params) or str(fallback_index)
    precursor_mz = None
    if "PEPMASS" in params:
        precursor_mz = parse_float(params["PEPMASS"].split()[0])
    rt_sec = None
    for key in ("RTINSECONDS", "RTINSECOND", "RT"):
        if key in params:
            rt_value = parse_float(params[key])
            if rt_value is not None:
                rt_sec = rt_value if key != "RT" else rt_value * 60.0
            break
    return Spectrum(
        feature_id=clean_id(feature_id),
        precursor_mz=precursor_mz,
        rt_sec=rt_sec,
        peaks=sorted(peaks),
        params=dict(params),
    )


def infer_ion_mode_from_spectra(spectra: Dict[str, Spectrum]) -> str:
    modes: List[str] = []
    for spectrum in spectra.values():
        for key in ("IONMODE", "ION_MODE", "POLARITY", "CHARGE"):
            mode = normalize_ion_mode(spectrum.params.get(key, ""))
            if mode:
                modes.append(mode)
    return summarize_ion_modes(modes)


def resolve_ion_mode(
    requested_mode: str,
    feature_info: Dict[str, object],
    spectra: Dict[str, Spectrum],
    paths: Sequence[Optional[Path]],
) -> Tuple[str, List[str]]:
    if requested_mode != "auto":
        return requested_mode, [f"由命令行 --ion-mode {requested_mode} 指定"]

    modes: List[str] = []
    evidence: List[str] = []

    feature_mode = str(feature_info.get("detected_ion_mode") or "")
    if feature_mode in {"positive", "negative", "both"}:
        evidence.append(f"feature table 检测为 {feature_mode}")
        if feature_mode == "both":
            modes.extend(["positive", "negative"])
        else:
            modes.append(feature_mode)

    spectra_mode = infer_ion_mode_from_spectra(spectra)
    if spectra_mode in {"positive", "negative", "both"}:
        evidence.append(f"MGF 检测为 {spectra_mode}")
        if spectra_mode == "both":
            modes.extend(["positive", "negative"])
        else:
            modes.append(spectra_mode)

    for path in paths:
        if path is None:
            continue
        path_mode = infer_ion_mode_from_text(path)
        if path_mode:
            modes.append(path_mode)
            evidence.append(f"路径 `{path}` 包含 {path_mode} 模式线索")

    resolved = summarize_ion_modes(modes)
    if resolved == "unknown":
        evidence.append("未检测到明确正负离子模式线索；按模式无关规则运行")
    return resolved, evidence


def extract_feature_id(params: Dict[str, str]) -> Optional[str]:
    for key in (
        "FEATURE_ID",
        "FEATUREID",
        "CLUSTERID",
        "CLUSTER_ID",
        "SCANS",
        "SCAN",
        "SPECTRUMID",
        "SPECTRUM_ID",
    ):
        if key in params and params[key].strip():
            return clean_id(params[key])
    title = params.get("TITLE", "")
    if title:
        patterns = [
            r"(?:FEATURE_ID|FEATUREID|CLUSTERID|CLUSTER_ID|SCANS|SCAN)\s*[=:]\s*([^\s;,]+)",
            r"(?:feature|cluster|scan)[ _-]*([0-9]+)",
        ]
        for pattern in patterns:
            match = re.search(pattern, title, flags=re.IGNORECASE)
            if match:
                return clean_id(match.group(1))
    return None


def load_features(
    path: Path,
    spectra: Dict[str, Spectrum],
    id_column: Optional[str],
    mz_column: Optional[str],
    rt_column: Optional[str],
    area_columns: Optional[str],
    rt_unit: str,
) -> Tuple[List[Feature], Dict[str, object]]:
    headers, rows, delimiter = read_table(path)
    id_col = find_column(headers, ID_ALIAS_FORMS, id_column)
    mz_col = find_column(headers, MZ_ALIAS_FORMS, mz_column)
    rt_col = find_column(headers, RT_ALIAS_FORMS, rt_column)
    ion_mode_col = find_column(headers, ION_MODE_ALIAS_FORMS)
    adduct_col = find_column(headers, alias_forms({"adduct", "ion adduct", "precursor adduct"}))
    charge_col = find_column(headers, alias_forms({"charge", "precursor charge"}))

    if id_col is None:
        raise ValueError(
            "Could not detect feature id column. Use --id-column to specify it."
        )
    if mz_col is None:
        raise ValueError("Could not detect m/z column. Use --mz-column to specify it.")

    raw_rt_values = []
    if rt_col:
        raw_rt_values = [
            value
            for value in (parse_float(row.get(rt_col, "")) for row in rows)
            if value is not None
        ]
    auto_scale = detect_auto_rt_scale(raw_rt_values)
    area_cols = detect_area_columns(headers, rows, id_col, mz_col, rt_col, area_columns)
    feature_ion_modes: List[str] = []
    for row in rows:
        for column in (ion_mode_col, adduct_col, charge_col):
            if not column:
                continue
            mode = normalize_ion_mode(row.get(column, ""))
            if mode:
                feature_ion_modes.append(mode)

    features: List[Feature] = []
    skipped_missing_mz = 0
    for row_number, row in enumerate(rows, start=1):
        feature_id = clean_id(row.get(id_col, "")) or str(row_number)
        spectrum = spectra.get(feature_id)
        mz = parse_float(row.get(mz_col, ""))
        if mz is None and spectrum and spectrum.precursor_mz is not None:
            mz = spectrum.precursor_mz
        if mz is None:
            skipped_missing_mz += 1
            continue
        rt_sec = None
        if rt_col:
            rt_sec = convert_rt_to_seconds(
                parse_float(row.get(rt_col, "")), rt_unit, rt_col, auto_scale
            )
        if rt_sec is None and spectrum and spectrum.rt_sec is not None:
            rt_sec = spectrum.rt_sec

        areas = [parse_float(row.get(column, "")) or 0.0 for column in area_cols]
        total_area = sum(value for value in areas if value > 0)
        features.append(
            Feature(
                feature_id=feature_id,
                mz=mz,
                rt_sec=rt_sec,
                areas=areas,
                total_area=total_area,
                metadata=row,
                spectrum=spectrum,
            )
        )

    info = {
        "delimiter": delimiter,
        "id_column": id_col,
        "mz_column": mz_col,
        "rt_column": rt_col,
        "ion_mode_column": ion_mode_col,
        "adduct_column": adduct_col,
        "charge_column": charge_col,
        "detected_ion_mode": summarize_ion_modes(feature_ion_modes),
        "area_columns": area_cols,
        "auto_rt_scale": auto_scale,
        "skipped_missing_mz": skipped_missing_mz,
    }
    return features, info


def load_loss_rules(path: Optional[Path], no_defaults: bool) -> List[LossRule]:
    rules: List[LossRule] = []
    if not no_defaults:
        rules.extend(LossRule(name=name, mass=mass, category=category) for name, mass, category in DEFAULT_LOSSES)
    if path is None:
        return rules
    if path.suffix.lower() == ".json":
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        if not isinstance(data, list):
            raise ValueError("Custom loss JSON must be a list of objects.")
        for item in data:
            name = str(item.get("name") or item.get("loss") or "").strip()
            mass = parse_float(item.get("mass"))
            category = str(item.get("category", "")).strip()
            if name and mass is not None:
                rules.append(LossRule(name=name, mass=mass, category=category))
        return rules

    headers, rows, _ = read_table(path)
    name_col = find_column(headers, alias_forms({"name", "loss", "neutral loss"}))
    mass_col = find_column(headers, alias_forms({"mass", "exact mass", "delta mz", "delta_mz"}))
    category_col = find_column(headers, alias_forms({"category", "class", "type"}))
    if name_col is None or mass_col is None:
        raise ValueError("Custom loss table needs name/loss and mass columns.")
    for row in rows:
        name = str(row.get(name_col, "")).strip()
        mass = parse_float(row.get(mass_col, ""))
        category = str(row.get(category_col, "")).strip() if category_col else ""
        if name and mass is not None:
            rules.append(LossRule(name=name, mass=mass, category=category))
    return rules


def edge_from_nodes_and_data(node_a: str, node_b: str, data: Dict[str, str]) -> Optional[Edge]:
    node_a = clean_cytoscape_node_id(node_a)
    node_b = clean_cytoscape_node_id(node_b)
    if not node_a or not node_b or node_a == node_b:
        return None
    return Edge(
        node_a=node_a,
        node_b=node_b,
        score=parse_float(value_by_alias(data, EDGE_SCORE_ALIAS_FORMS)),
        delta_mz=parse_float(value_by_alias(data, EDGE_DELTA_ALIAS_FORMS)),
        annotation=value_by_alias(data, EDGE_ANNOTATION_ALIAS_FORMS),
    )


def load_edge_table(path: Path) -> EdgeStore:
    store = EdgeStore()
    headers, rows, _ = read_table(path)
    node1_col = find_column(headers, NODE1_ALIAS_FORMS)
    node2_col = find_column(headers, NODE2_ALIAS_FORMS)
    edge_name_col = find_column(headers, EDGE_NAME_ALIAS_FORMS)
    score_col = find_column(headers, EDGE_SCORE_ALIAS_FORMS)
    delta_col = find_column(headers, EDGE_DELTA_ALIAS_FORMS)
    annotation_col = find_column(headers, EDGE_ANNOTATION_ALIAS_FORMS)

    for row in rows:
        node_a = clean_cytoscape_node_id(row.get(node1_col, "")) if node1_col else ""
        node_b = clean_cytoscape_node_id(row.get(node2_col, "")) if node2_col else ""
        if (not node_a or not node_b) and edge_name_col:
            parsed_edge_name = parse_cytoscape_edge_name(row.get(edge_name_col, ""))
            if parsed_edge_name:
                node_a, node_b = parsed_edge_name
        if (not node_a or not node_b) and len(headers) >= 2 and not edge_name_col:
            node_a = clean_cytoscape_node_id(row.get(headers[0], ""))
            node_b = clean_cytoscape_node_id(row.get(headers[1], ""))
        if not node_a or not node_b or node_a == node_b:
            continue
        edge = Edge(
            node_a=node_a,
            node_b=node_b,
            score=parse_float(row.get(score_col, "")) if score_col else None,
            delta_mz=parse_float(row.get(delta_col, "")) if delta_col else None,
            annotation=str(row.get(annotation_col, "")).strip() if annotation_col else "",
        )
        store.add(edge)
    return store


def graphml_data(element: ET.Element, key_names: Dict[str, str]) -> Dict[str, str]:
    data: Dict[str, str] = {}
    for child in xml_children(element, "data"):
        key = child.attrib.get("key", "")
        name = key_names.get(key, key)
        value = (child.text or "").strip()
        if name:
            data[name] = value
    return data


def load_graphml_edges_from_text(text: str, label: str) -> EdgeStore:
    store = EdgeStore()
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError(f"Could not parse GraphML file {label}: {exc}") from exc

    key_names: Dict[str, str] = {}
    for element in root.iter():
        if xml_local_name(element.tag) != "key":
            continue
        key_id = element.attrib.get("id", "")
        attr_name = (
            element.attrib.get("attr.name")
            or element.attrib.get("attrname")
            or element.attrib.get("name")
            or key_id
        )
        if key_id:
            key_names[key_id] = attr_name

    node_labels: Dict[str, str] = {}
    for element in root.iter():
        if xml_local_name(element.tag) != "node":
            continue
        node_id = element.attrib.get("id", "")
        if not node_id:
            continue
        node_labels[node_id] = first_node_label(graphml_data(element, key_names), node_id)

    for element in root.iter():
        if xml_local_name(element.tag) != "edge":
            continue
        source = element.attrib.get("source", "")
        target = element.attrib.get("target", "")
        edge = edge_from_nodes_and_data(
            node_labels.get(source, source),
            node_labels.get(target, target),
            graphml_data(element, key_names),
        )
        if edge:
            store.add(edge)
    return store


def xgmml_attributes(element: ET.Element) -> Dict[str, str]:
    data: Dict[str, str] = {}
    for child in xml_children(element, "att"):
        name = child.attrib.get("name") or child.attrib.get("label") or ""
        value = child.attrib.get("value")
        if value is None:
            value = (child.text or "").strip()
        if name:
            data[name] = str(value).strip()
    return data


def load_xgmml_edges_from_text(text: str, label: str) -> EdgeStore:
    store = EdgeStore()
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError(f"Could not parse XGMML file {label}: {exc}") from exc

    node_labels: Dict[str, str] = {}
    for element in root.iter():
        if xml_local_name(element.tag) != "node":
            continue
        node_id = element.attrib.get("id", "")
        label_text = element.attrib.get("label", "")
        attrs = xgmml_attributes(element)
        if node_id:
            node_labels[node_id] = first_node_label(attrs, label_text or node_id)

    for element in root.iter():
        if xml_local_name(element.tag) != "edge":
            continue
        source = element.attrib.get("source", "")
        target = element.attrib.get("target", "")
        attrs = xgmml_attributes(element)
        edge = edge_from_nodes_and_data(
            node_labels.get(source, source),
            node_labels.get(target, target),
            attrs,
        )
        if edge:
            store.add(edge)
    return store


def merge_edge_stores(target: EdgeStore, source: EdgeStore) -> None:
    for edge in source._edges.values():
        target.add(edge)


def load_xml_network_edges(path: Path) -> EdgeStore:
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    suffix = path.suffix.lower()
    if suffix == ".graphml":
        return load_graphml_edges_from_text(text, str(path))
    if suffix == ".xgmml":
        return load_xgmml_edges_from_text(text, str(path))

    errors = []
    for parser in (load_xgmml_edges_from_text, load_graphml_edges_from_text):
        try:
            store = parser(text, str(path))
            if len(store):
                return store
        except ValueError as exc:
            errors.append(str(exc))
    raise ValueError(f"Could not parse Cytoscape XML network {path}. {'; '.join(errors)}")


def load_cytoscape_session_edges(path: Path) -> EdgeStore:
    store = EdgeStore()
    parse_errors: List[str] = []
    try:
        archive = zipfile.ZipFile(path)
    except zipfile.BadZipFile as exc:
        raise ValueError(f"Cytoscape .cys session is not a readable ZIP archive: {path}") from exc

    with archive:
        candidates = [
            name
            for name in archive.namelist()
            if Path(name).suffix.lower() in {".xgmml", ".graphml", ".xml"}
        ]
        for name in candidates:
            text = archive.read(name).decode("utf-8", errors="replace")
            suffix = Path(name).suffix.lower()
            parsers = (
                (load_graphml_edges_from_text,)
                if suffix == ".graphml"
                else (load_xgmml_edges_from_text, load_graphml_edges_from_text)
            )
            for parser in parsers:
                try:
                    parsed = parser(text, f"{path}!{name}")
                    if len(parsed):
                        merge_edge_stores(store, parsed)
                        break
                except ValueError as exc:
                    parse_errors.append(str(exc))
    if len(store) == 0:
        detail = "; ".join(parse_errors[:3])
        raise ValueError(
            f"No edges could be extracted from Cytoscape session {path}. "
            "Try exporting the network edge table as CSV/TSV from Cytoscape."
            + (f" Parser details: {detail}" if detail else "")
        )
    return store


def load_edges(path: Optional[Path]) -> EdgeStore:
    if path is None:
        return EdgeStore()
    suffix = path.suffix.lower()
    if suffix == ".cys":
        return load_cytoscape_session_edges(path)
    if suffix in {".graphml", ".xgmml", ".xml"}:
        return load_xml_network_edges(path)
    return load_edge_table(path)


IIMN_NETWORK_HINTS = (
    "iimn",
    "iin",
    "ion identity",
    "ion_identity",
    "adduct",
    "isotope",
    "neutral loss",
    "in-source",
    "insource",
    "similar chromatogram",
    "precursor ion in higher m/z",
    "higher m/z's ms/ms",
    "dm/z",
    "_dm/z",
)

FBMN_NETWORK_HINTS = (
    "fbmn",
    "feature-based",
    "feature based",
    "networking_pairs",
    "molecular_network_graphml",
    "cosine",
)


def edge_kind(edge: Edge) -> str:
    annotation = (edge.annotation or "").lower()
    if any(hint in annotation for hint in IIMN_NETWORK_HINTS):
        return "iimn"
    if any(hint in annotation for hint in FBMN_NETWORK_HINTS):
        return "fbmn"
    if edge.score is not None:
        return "fbmn"
    return "generic"


def split_auto_network_edges(edges: EdgeStore) -> Tuple[EdgeStore, EdgeStore, EdgeStore]:
    fbmn_edges = EdgeStore()
    iimn_edges = EdgeStore()
    generic_edges = EdgeStore()
    for edge in edges.values():
        kind = edge_kind(edge)
        if kind == "fbmn":
            fbmn_edges.add(edge)
        elif kind == "iimn":
            iimn_edges.add(edge)
        else:
            generic_edges.add(edge)
    return fbmn_edges, iimn_edges, generic_edges


def infer_cytoscape_network_kind(path: Path, edges: EdgeStore) -> str:
    path_text = " ".join([path.name.lower(), path.parent.name.lower()])

    split_fbmn, split_iimn, split_generic = split_auto_network_edges(edges)
    non_empty = sum(1 for store in (split_fbmn, split_iimn, split_generic) if len(store))
    if non_empty > 1:
        return "mixed"
    if len(split_fbmn):
        return "fbmn"
    if len(split_iimn):
        return "iimn"
    if len(split_generic):
        return "generic"

    if any(hint in path_text for hint in IIMN_NETWORK_HINTS):
        return "iimn"
    if any(hint in path_text for hint in FBMN_NETWORK_HINTS):
        return "fbmn"
    return "generic"


def load_network_inputs(args: argparse.Namespace) -> Tuple[EdgeStore, EdgeStore, EdgeStore, List[str]]:
    fbmn_edges = load_edges(args.network_edges)
    iimn_edges = load_edges(args.iimn_edges)
    generic_edges = EdgeStore()
    notes: List[str] = []

    if args.network_edges:
        notes.append(f"FBMN谱图网络输入: {args.network_edges} ({len(fbmn_edges)} edges)")
    if args.iimn_edges:
        notes.append(f"IIMN/IIN离子身份输入: {args.iimn_edges} ({len(iimn_edges)} edges)")

    for network_path in args.cytoscape_network or []:
        loaded = load_edges(network_path)
        network_kind = args.cytoscape_network_kind
        if network_kind == "auto":
            split_fbmn, split_iimn, split_generic = split_auto_network_edges(loaded)
            merge_edge_stores(fbmn_edges, split_fbmn)
            merge_edge_stores(iimn_edges, split_iimn)
            merge_edge_stores(generic_edges, split_generic)
            notes.append(
                f"Cytoscape网络输入: {network_path} -> 自动逐边识别 "
                f"(FBMN谱图网络 {len(split_fbmn)} edges; "
                f"IIMN/IIN离子身份关系 {len(split_iimn)} edges; "
                f"通用Cytoscape网络 {len(split_generic)} edges)"
            )
            continue
        if network_kind == "fbmn":
            merge_edge_stores(fbmn_edges, loaded)
            label = "FBMN谱图网络"
        elif network_kind == "iimn":
            merge_edge_stores(iimn_edges, loaded)
            label = "IIMN/IIN离子身份关系"
        else:
            merge_edge_stores(generic_edges, loaded)
            label = "通用Cytoscape网络连接"
        notes.append(f"Cytoscape网络输入: {network_path} -> {label} ({len(loaded)} edges)")

    return fbmn_edges, iimn_edges, generic_edges, notes


def match_loss(
    mass_diff: float, rules: Sequence[LossRule], tolerance_da: float, tolerance_ppm: float
) -> Optional[LossMatch]:
    best: Optional[LossMatch] = None
    for rule in rules:
        tolerance = max(tolerance_da, rule.mass * tolerance_ppm / 1_000_000.0)
        error = mass_diff - rule.mass
        abs_error = abs(error)
        if abs_error > tolerance:
            continue
        error_ppm = error / rule.mass * 1_000_000.0 if rule.mass else math.nan
        candidate = LossMatch(
            name=rule.name,
            mass=rule.mass,
            error_da=error,
            error_ppm=error_ppm,
            category=rule.category,
        )
        if best is None or abs(candidate.error_da) < abs(best.error_da):
            best = candidate
    return best


def normalized_peaks(
    peaks: Sequence[Tuple[float, float]], top_n: int, min_relative_intensity: float
) -> List[Tuple[float, float]]:
    if not peaks:
        return []
    max_intensity = max(intensity for _, intensity in peaks)
    if max_intensity <= 0:
        return []
    filtered = [
        (mz, math.sqrt(intensity))
        for mz, intensity in peaks
        if intensity > 0 and intensity / max_intensity >= min_relative_intensity
    ]
    if top_n > 0 and len(filtered) > top_n:
        filtered = sorted(filtered, key=lambda item: item[1], reverse=True)[:top_n]
    norm = math.sqrt(sum(intensity * intensity for _, intensity in filtered))
    if norm == 0:
        return []
    return sorted((mz, intensity / norm) for mz, intensity in filtered)


def spectral_similarity(
    parent: Optional[Spectrum],
    child: Optional[Spectrum],
    tolerance_da: float,
    top_n: int,
    min_relative_intensity: float,
) -> SimilarityResult:
    if parent is None or child is None:
        return SimilarityResult()
    parent_peaks = normalized_peaks(parent.peaks, top_n, min_relative_intensity)
    child_peaks = normalized_peaks(child.peaks, top_n, min_relative_intensity)
    if not parent_peaks or not child_peaks:
        return SimilarityResult()

    matches: List[Tuple[int, int, float]] = []
    j_start = 0
    for child_index, (child_mz, child_intensity) in enumerate(child_peaks):
        while j_start < len(parent_peaks) and parent_peaks[j_start][0] < child_mz - tolerance_da:
            j_start += 1
        best_parent_index = None
        best_product = -1.0
        j = j_start
        while j < len(parent_peaks) and parent_peaks[j][0] <= child_mz + tolerance_da:
            product = child_intensity * parent_peaks[j][1]
            if product > best_product:
                best_product = product
                best_parent_index = j
            j += 1
        if best_parent_index is not None:
            matches.append((child_index, best_parent_index, best_product))

    matches.sort(key=lambda item: item[2], reverse=True)
    used_child = set()
    used_parent = set()
    dot = 0.0
    child_coverage = 0.0
    matched_count = 0
    for child_index, parent_index, product in matches:
        if child_index in used_child or parent_index in used_parent:
            continue
        used_child.add(child_index)
        used_parent.add(parent_index)
        dot += product
        child_coverage += child_peaks[child_index][1] ** 2
        matched_count += 1

    return SimilarityResult(
        cosine=dot if matched_count else 0.0,
        child_peak_coverage=child_coverage if matched_count else 0.0,
        matched_peaks=matched_count,
    )


def pearson(values_a: Sequence[float], values_b: Sequence[float]) -> Optional[float]:
    pairs = [
        (float(a), float(b))
        for a, b in zip(values_a, values_b)
        if math.isfinite(float(a)) and math.isfinite(float(b))
    ]
    if len(pairs) < 2:
        return None
    mean_a = sum(a for a, _ in pairs) / len(pairs)
    mean_b = sum(b for _, b in pairs) / len(pairs)
    numerator = sum((a - mean_a) * (b - mean_b) for a, b in pairs)
    denominator_a = math.sqrt(sum((a - mean_a) ** 2 for a, _ in pairs))
    denominator_b = math.sqrt(sum((b - mean_b) ** 2 for _, b in pairs))
    denominator = denominator_a * denominator_b
    if denominator == 0:
        return None
    return numerator / denominator


def score_pair(
    parent: Feature,
    fragment: Feature,
    loss: Optional[LossMatch],
    msms: SimilarityResult,
    fbmn_edge: Optional[Edge],
    iimn_edge: Optional[Edge],
    cytoscape_edge: Optional[Edge],
    args: argparse.Namespace,
) -> Tuple[float, str, List[str], List[str], str]:
    score = 0.0
    evidence: List[str] = []
    categories: List[str] = []

    if loss:
        score += 3.0
        categories.append("neutral_loss")
        evidence.append(
            f"m/z差值匹配中性丢失 {loss.name} (误差 {loss.error_da:+.5f} Da)"
        )

    rt_diff = rt_difference(parent, fragment)
    if rt_diff is not None:
        if rt_diff <= args.strict_rt_sec:
            score += 3.0
            categories.append("coelution")
            evidence.append(f"RT高度接近 ({rt_diff:.2f} s)")
        elif rt_diff <= args.rt_window_sec:
            score += 2.0
            categories.append("coelution")
            evidence.append(f"RT接近 ({rt_diff:.2f} s)")
        elif rt_diff <= args.candidate_rt_sec:
            score += 1.0
            categories.append("coelution_weak")
            evidence.append(f"RT在宽松窗口内 ({rt_diff:.2f} s)")

    ratio = area_ratio(parent, fragment)
    if ratio is not None:
        if 0 < ratio <= args.strong_area_ratio:
            score += 2.0
            categories.append("area_ratio")
            evidence.append(f"疑似裂解峰总面积低于母体 ({ratio:.3f})")
        elif 0 < ratio <= args.max_fragment_parent_ratio:
            score += 1.0
            categories.append("area_ratio")
            evidence.append(f"疑似裂解峰面积不高于母体过多 ({ratio:.3f})")

    corr = pearson(parent.areas, fragment.areas)
    if corr is not None:
        if corr >= args.strong_area_correlation:
            score += 2.0
            categories.append("area_correlation")
            evidence.append(f"样本间峰面积强相关 (r={corr:.3f})")
        elif corr >= args.min_area_correlation:
            score += 1.0
            categories.append("area_correlation")
            evidence.append(f"样本间峰面积相关 (r={corr:.3f})")

    msms_value = msms.evidence_value
    if msms_value is not None:
        if msms_value >= args.strong_msms_similarity:
            score += 3.0
            categories.append("msms_similarity")
            evidence.append(
                f"MS/MS高度相似或子谱覆盖高 (cos={msms.cosine:.3f}, coverage={msms.child_peak_coverage:.3f})"
            )
        elif msms_value >= args.min_msms_similarity:
            score += 2.0
            categories.append("msms_similarity")
            evidence.append(
                f"MS/MS相似或子谱覆盖支持 (cos={msms.cosine:.3f}, coverage={msms.child_peak_coverage:.3f})"
            )
        elif msms_value >= args.weak_msms_similarity:
            score += 1.0
            categories.append("msms_similarity_weak")
            evidence.append(
                f"MS/MS弱相似 (cos={msms.cosine:.3f}, coverage={msms.child_peak_coverage:.3f})"
            )

    if fbmn_edge:
        edge_score = fbmn_edge.score
        if edge_score is not None and edge_score >= args.min_msms_similarity:
            score += 2.0
            evidence.append(f"FBMN谱图网络边连接且边分数较高 ({edge_score:.3f})")
        else:
            score += 1.0
            evidence.append("FBMN谱图网络边连接")
        categories.append("fbmn_edge")

    if iimn_edge:
        score += 2.0
        categories.append("iimn_edge")
        if iimn_edge.annotation:
            evidence.append(f"IIMN/IIN离子身份连接: {iimn_edge.annotation}")
        else:
            evidence.append("IIMN/IIN离子身份连接")

    if cytoscape_edge:
        score += 1.0
        categories.append("cytoscape_network_edge")
        if cytoscape_edge.annotation:
            evidence.append(f"Cytoscape网络连接: {cytoscape_edge.annotation}")
        else:
            evidence.append("Cytoscape网络连接")

    unique_categories = list(dict.fromkeys(categories))
    strong_loss_match = loss is not None and (
        abs(loss.error_da) <= 0.005 or abs(loss.error_ppm) <= args.mass_tolerance_ppm
    )
    medium_identity = loss is not None or iimn_edge is not None
    strong_identity = strong_loss_match or iimn_edge is not None
    rt_strong = rt_diff is not None and rt_diff <= args.strict_rt_sec
    rt_medium = rt_diff is not None and rt_diff <= args.rt_window_sec
    corr_strong = corr is not None and corr >= args.strong_area_correlation
    corr_medium = corr is not None and corr >= args.min_area_correlation
    ratio_strong = ratio is not None and 0 < ratio <= args.strong_area_ratio
    ratio_ok = ratio is not None and 0 < ratio <= 1.0
    ratio_medium = ratio is not None and 0 < ratio <= args.max_fragment_parent_ratio
    fbmn_medium = (
        fbmn_edge is not None
        and fbmn_edge.score is not None
        and fbmn_edge.score >= 0.60
    )
    spectral_or_network_medium = (
        (msms_value is not None and msms_value >= args.min_msms_similarity)
        or fbmn_medium
        or cytoscape_edge is not None
    )

    high_rule = rt_strong and corr_strong and ratio_strong and strong_identity
    medium_identity_rule = (
        rt_medium
        and corr_medium
        and ratio_medium
        and (medium_identity or spectral_or_network_medium)
        and len(unique_categories) >= 3
    )
    medium_unknown_loss_rule = (
        rt_strong
        and corr_strong
        and ratio_ok
        and spectral_or_network_medium
    )

    if high_rule:
        confidence = "high"
        suggested_action = (
            "符合强源内裂解证据链：保留母体节点；源内裂解节点降级；"
            "不建议作为独立化合物重复鉴定；在最终注释表中并入母体证据链。"
        )
    elif medium_identity_rule or medium_unknown_loss_rule:
        confidence = "medium"
        suggested_action = (
            "标记为疑似源内裂解；降低独立注释优先级；结合EIC、原始MS1/MS2、"
            "离子源条件和标准品信息人工复核。"
        )
    else:
        confidence = "low"
        suggested_action = (
            "作为低置信提示保留；暂不直接删除节点；需要人工复核后再决定是否作为独立化合物。"
        )

    return score, confidence, evidence, unique_categories, suggested_action


def rt_difference(parent: Feature, fragment: Feature) -> Optional[float]:
    if parent.rt_sec is None or fragment.rt_sec is None:
        return None
    return abs(parent.rt_sec - fragment.rt_sec)


def area_ratio(parent: Feature, fragment: Feature) -> Optional[float]:
    if parent.total_area <= 0:
        return None
    return fragment.total_area / parent.total_area


def iter_candidate_pairs(
    features: Sequence[Feature],
    min_mass_diff: float,
    max_mass_diff: float,
    candidate_rt_sec: float,
) -> Iterable[Tuple[Feature, Feature]]:
    with_rt = [feature for feature in features if feature.rt_sec is not None]
    without_rt = [feature for feature in features if feature.rt_sec is None]
    with_rt_sorted = sorted(with_rt, key=lambda item: item.rt_sec or 0.0)
    rt_values = [feature.rt_sec or 0.0 for feature in with_rt_sorted]

    for fragment in with_rt_sorted:
        assert fragment.rt_sec is not None
        left = bisect.bisect_left(rt_values, fragment.rt_sec - candidate_rt_sec)
        right = bisect.bisect_right(rt_values, fragment.rt_sec + candidate_rt_sec)
        for parent in with_rt_sorted[left:right]:
            if parent.feature_id == fragment.feature_id:
                continue
            mass_diff = parent.mz - fragment.mz
            if min_mass_diff <= mass_diff <= max_mass_diff:
                yield parent, fragment

    all_features = list(features)
    for fragment in without_rt:
        for parent in all_features:
            if parent.feature_id == fragment.feature_id:
                continue
            mass_diff = parent.mz - fragment.mz
            if min_mass_diff <= mass_diff <= max_mass_diff:
                yield parent, fragment


def evaluate_candidates(
    features: Sequence[Feature],
    losses: Sequence[LossRule],
    fbmn_edges: EdgeStore,
    iimn_edges: EdgeStore,
    cytoscape_edges: EdgeStore,
    args: argparse.Namespace,
) -> List[CandidateResult]:
    results: List[CandidateResult] = []
    for parent, fragment in iter_candidate_pairs(
        features, args.min_mass_diff, args.max_mass_diff, args.candidate_rt_sec
    ):
        mass_diff = parent.mz - fragment.mz
        loss = match_loss(
            mass_diff,
            losses,
            tolerance_da=args.mass_tolerance_da,
            tolerance_ppm=args.mass_tolerance_ppm,
        )
        msms = spectral_similarity(
            parent.spectrum,
            fragment.spectrum,
            tolerance_da=args.msms_tolerance_da,
            top_n=args.top_n_peaks,
            min_relative_intensity=args.min_relative_peak_intensity,
        )
        fbmn_edge = fbmn_edges.get(parent.feature_id, fragment.feature_id)
        iimn_edge = iimn_edges.get(parent.feature_id, fragment.feature_id)
        cytoscape_edge = cytoscape_edges.get(parent.feature_id, fragment.feature_id)
        score, confidence, evidence, categories, suggested_action = score_pair(
            parent, fragment, loss, msms, fbmn_edge, iimn_edge, cytoscape_edge, args
        )
        if score < args.min_report_score:
            continue
        results.append(
            CandidateResult(
                parent_id=parent.feature_id,
                fragment_id=fragment.feature_id,
                parent_compound_annotation=infer_parent_compound_annotation(parent),
                parent_mz=parent.mz,
                fragment_mz=fragment.mz,
                mass_diff_da=mass_diff,
                loss_match=loss,
                parent_rt_sec=parent.rt_sec,
                fragment_rt_sec=fragment.rt_sec,
                rt_diff_sec=rt_difference(parent, fragment),
                parent_area_total=parent.total_area,
                fragment_area_total=fragment.total_area,
                area_ratio=area_ratio(parent, fragment),
                area_pearson_r=pearson(parent.areas, fragment.areas),
                msms=msms,
                fbmn_edge=fbmn_edge,
                iimn_edge=iimn_edge,
                cytoscape_edge=cytoscape_edge,
                score=score,
                confidence=confidence,
                evidence=evidence,
                categories=categories,
                suggested_action=suggested_action,
            )
        )

    results.sort(
        key=lambda item: (
            item.fragment_id,
            -item.score,
            item.rt_diff_sec if item.rt_diff_sec is not None else math.inf,
            abs(item.loss_match.error_da) if item.loss_match else math.inf,
        )
    )
    if args.max_parents_per_fragment <= 0:
        return sorted(results, key=lambda item: (-item.score, item.fragment_id))

    selected: List[CandidateResult] = []
    counts: Dict[str, int] = defaultdict(int)
    for result in results:
        if counts[result.fragment_id] >= args.max_parents_per_fragment:
            continue
        selected.append(result)
        counts[result.fragment_id] += 1
    return sorted(selected, key=lambda item: (-item.score, item.fragment_id))


def write_csv_report(results: Sequence[CandidateResult], path: Path) -> None:
    fieldnames = [
        "fragment_id",
        "parent_id",
        "可能来源母体节点",
        "annotation_correction_note",
        "parent_mz",
        "fragment_mz",
        "mass_diff_da",
        "matched_neutral_loss",
        "neutral_loss_type",
        "loss_error_da",
        "loss_error_ppm",
        "parent_rt_sec",
        "fragment_rt_sec",
        "rt_diff_sec",
        "parent_area_total",
        "fragment_area_total",
        "fragment_parent_area_ratio",
        "area_pearson_r",
        "msms_cosine",
        "msms_child_peak_coverage",
        "msms_matched_peaks",
        "fbmn_edge_score",
        "iimn_connected",
        "iimn_annotation",
        "cytoscape_network_connected",
        "cytoscape_network_annotation",
        "score",
        "evidence_count",
        "judgement_basis",
        "confidence",
        "suggested_action",
        "evidence",
    ]
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            writer.writerow(result.to_row())


def write_node_reclassification(results: Sequence[CandidateResult], path: Path) -> None:
    best_by_fragment: Dict[str, CandidateResult] = {}
    for result in sorted(results, key=lambda item: -item.score):
        best_by_fragment.setdefault(result.fragment_id, result)
    fieldnames = [
        "fragment_id",
        "assigned_parent_id",
        "可能来源母体节点",
        "annotation_correction_note",
        "confidence",
        "score",
        "status",
        "recommended_annotation_policy",
    ]
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for fragment_id, result in sorted(best_by_fragment.items()):
            if result.confidence == "high":
                status = "likely_in_source_fragment"
            elif result.confidence == "medium":
                status = "suspected_in_source_fragment"
            else:
                status = "low_confidence_candidate"
            writer.writerow(
                {
                    "fragment_id": fragment_id,
                    "assigned_parent_id": result.parent_id,
                    "可能来源母体节点": result.possible_source_parent_node,
                    "annotation_correction_note": result.annotation_correction_note,
                    "confidence": result.confidence,
                    "score": f"{result.score:.1f}",
                    "status": status,
                    "recommended_annotation_policy": result.suggested_action,
                }
            )


def write_markdown_report(
    results: Sequence[CandidateResult],
    path: Path,
    feature_count: int,
    spectra_count: int,
    fbmn_edge_count: int,
    iimn_edge_count: int,
    cytoscape_edge_count: int,
    feature_info: Dict[str, object],
    args: argparse.Namespace,
) -> None:
    counts = Counter(result.confidence for result in results)
    generated_at = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines = [
        "# ISF-ReClass 源内裂解假阳性识别与注释纠偏报告",
        "",
        f"- 生成时间: {generated_at}",
        f"- 分析节点数: {feature_count}",
        f"- MGF谱图数: {spectra_count}",
        f"- FBMN谱图网络边数: {fbmn_edge_count}",
        f"- IIMN/IIN离子身份边数: {iimn_edge_count}",
        f"- 通用Cytoscape网络边数: {cytoscape_edge_count}",
        f"- 报告候选数: {len(results)}",
        f"- 置信度统计: high={counts.get('high', 0)}, medium={counts.get('medium', 0)}, low={counts.get('low', 0)}",
        "",
        "## 判定原则",
        "",
        "ISF-ReClass 不修改原始谱图，只根据节点级证据识别可能由母体化合物源内裂解产生的低 m/z 假阳性节点。",
        "综合证据包括 m/z 差值与常见中性丢失、RT接近程度、峰面积比例和样本间相关性、MS/MS相似性、FBMN谱图网络边连接以及IIMN/IIN离子身份连接。",
        "",
        "## 输入识别",
        "",
        f"- feature id列: `{feature_info.get('id_column')}`",
        f"- m/z列: `{feature_info.get('mz_column')}`",
        f"- RT列: `{feature_info.get('rt_column')}`",
        f"- RT自动判定单位: `{feature_info.get('auto_rt_scale')}`",
        f"- 离子模式参数: `{args.ion_mode}`",
        f"- 实际运行离子模式: `{getattr(args, 'effective_ion_mode', 'unknown')}`",
        f"- 离子模式判断依据: {getattr(args, 'ion_mode_evidence', '')}",
        f"- 峰面积列数: {len(feature_info.get('area_columns', []))}",
        f"- 缺失m/z而跳过的行数: {feature_info.get('skipped_missing_mz')}",
        "",
        "## 主要参数",
        "",
        f"- 候选RT窗口: {args.candidate_rt_sec} s",
        f"- 中性丢失匹配误差: max({args.mass_tolerance_da} Da, {args.mass_tolerance_ppm} ppm)",
        f"- MS/MS峰匹配误差: {args.msms_tolerance_da} Da",
        f"- 每个疑似裂解节点最多归属母体数: {args.max_parents_per_fragment}",
        "",
    ]

    cytoscape_notes = feature_info.get("cytoscape_network_inputs") or []
    if cytoscape_notes:
        lines.extend(["## Cytoscape网络输入", ""])
        lines.extend(f"- {note}" for note in cytoscape_notes)
        lines.append("")

    if not results:
        lines.extend(
            [
                "## 结果",
                "",
                "未发现达到报告阈值的疑似源内裂解假阳性节点。",
                "",
            ]
        )
    else:
        lines.extend(
            [
                "## 候选结果",
                "",
                "|疑似源内裂解节点ID|对应母体节点ID|可能来源母体节点|m/z差值Da|RT差s|可能的中性丢失类型|峰面积比|判断依据|置信度等级|建议操作|",
                "|---|---|---|---:|---:|---|---:|---|---|---|",
            ]
        )
        for result in results[:200]:
            row = result.to_row()
            lines.append(
                "|{fragment}|{parent}|{source_parent}|{mass}|{rt}|{loss_type}|{ratio}|{basis}|{confidence}|{action}|".format(
                    fragment=markdown_cell(row["fragment_id"]),
                    parent=markdown_cell(row["parent_id"]),
                    source_parent=markdown_cell(row["可能来源母体节点"]),
                    mass=row["mass_diff_da"],
                    rt=row["rt_diff_sec"],
                    loss_type=markdown_cell(row["neutral_loss_type"]),
                    ratio=row["fragment_parent_area_ratio"],
                    basis=markdown_cell(row["judgement_basis"]),
                    confidence=row["confidence"],
                    action=markdown_cell(row["suggested_action"]),
                )
            )
        if len(results) > 200:
            lines.append("")
            lines.append(f"仅在Markdown中显示前200条；完整结果见CSV报告，共 {len(results)} 条。")
        lines.append("")
        lines.append("## 证据明细")
        lines.append("")
        for result in results[:100]:
            lines.append(
                f"- {result.annotation_correction_note} 置信度 `{result.confidence}`，score={result.score:.1f}。判断依据："
                + "; ".join(result.evidence)
            )
        if len(results) > 100:
            lines.append("")
            lines.append("证据明细仅显示前100条；完整证据见CSV。")
        lines.append("")

    path.write_text("\n".join(lines), encoding="utf-8")


def write_json_summary(
    results: Sequence[CandidateResult],
    path: Path,
    feature_info: Dict[str, object],
    args: argparse.Namespace,
) -> None:
    counts = Counter(result.confidence for result in results)
    data = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "candidate_count": len(results),
        "confidence_counts": dict(counts),
        "feature_table_detection": feature_info,
        "parameters": {
            key: value
            for key, value in vars(args).items()
            if isinstance(value, (str, int, float, bool, type(None)))
        },
        "results": [result.to_row() for result in results],
    }
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")


def ion_mode_filename_prefix(ion_mode: str) -> str:
    return {
        "positive": "positive_",
        "negative": "negative_",
        "both": "positive_negative_",
    }.get(ion_mode, "unknown_mode_")


def sanitize_output_folder_name(name: str) -> str:
    cleaned = re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", str(name or "").strip())
    cleaned = re.sub(r"\s+", "_", cleaned).strip(" ._")
    return cleaned or "insource_fragment_candidates"


RESULT_FOLDER_SUFFIX = "_\u5047\u9633\u6027\u9274\u5b9a\u7ed3\u679c"


def result_output_dir(parent_dir: Path) -> Path:
    if parent_dir.name.endswith(RESULT_FOLDER_SUFFIX):
        return parent_dir
    folder_name = f"{sanitize_output_folder_name(parent_dir.name)}{RESULT_FOLDER_SUFFIX}"
    return parent_dir / folder_name


def first_network_input_path(args: argparse.Namespace) -> Optional[Path]:
    if args.cytoscape_network:
        return args.cytoscape_network[0]
    return args.network_edges or args.iimn_edges or args.feature_table


def resolve_output_dir(args: argparse.Namespace) -> Path:
    if args.out_dir is not None:
        return result_output_dir(args.out_dir)
    source = first_network_input_path(args)
    if source is None:
        return Path(f"insource_fragment_candidates{RESULT_FOLDER_SUFFIX}")
    folder_name = source.stem if source.suffix else source.name
    return Path(f"{sanitize_output_folder_name(folder_name)}{RESULT_FOLDER_SUFFIX}")


def output_file_base_name(args: argparse.Namespace) -> str:
    if args.out_dir is not None:
        output_name = args.out_dir.name
        if output_name.endswith(RESULT_FOLDER_SUFFIX):
            output_name = output_name[: -len(RESULT_FOLDER_SUFFIX)]
        return sanitize_output_folder_name(output_name)
    source = first_network_input_path(args)
    if source is None:
        return "insource_fragment_candidates"
    base_name = source.stem if source.suffix else source.name
    return sanitize_output_folder_name(base_name)


def output_file_name(args: argparse.Namespace, ion_mode: str, report_suffix: str, extension: str) -> str:
    base_name = output_file_base_name(args)
    mode_prefix = ion_mode_filename_prefix(ion_mode).rstrip("_")
    if mode_prefix:
        return f"{base_name}_{mode_prefix}_{report_suffix}.{extension}"
    return f"{base_name}_{report_suffix}.{extension}"


def maybe_write_xlsx(results: Sequence[CandidateResult], path: Path) -> Optional[str]:
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError:
        return "未安装 openpyxl，已跳过 XLSX 输出。CSV/Markdown/JSON 已正常生成。"

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "insource_candidates"
    rows = [result.to_row() for result in results]
    headers = list(rows[0].keys()) if rows else list(CandidateResult.__annotations__.keys())
    if not rows:
        headers = [
            "fragment_id",
            "parent_id",
            "可能来源母体节点",
            "mass_diff_da",
            "rt_diff_sec",
            "neutral_loss_type",
            "judgement_basis",
            "confidence",
            "suggested_action",
            "annotation_correction_note",
            "evidence",
        ]
    sheet.append(headers)
    header_fill = PatternFill("solid", fgColor="D9EAF7")
    for cell in sheet[1]:
        cell.font = Font(bold=True)
        cell.fill = header_fill
    for row in rows:
        sheet.append([row.get(header, "") for header in headers])
    for column_index, header in enumerate(headers, start=1):
        width = min(max(len(str(header)) + 2, 12), 48)
        for cell in sheet[get_column_letter(column_index)]:
            width = min(max(width, len(str(cell.value or "")) + 2), 60)
        sheet.column_dimensions[get_column_letter(column_index)].width = width
    workbook.save(path)
    return None


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "ISF-ReClass identifies likely in-source fragmentation false-positive nodes in "
            "GNPS FBMN workflow outputs plus optional IIMN/IIN ion-identity relationships."
        )
    )
    parser.add_argument("--feature-table", required=True, type=Path, help="Feature quant table CSV/TSV.")
    parser.add_argument("--mgf", type=Path, help="MGF/MS/MS file with FEATURE_ID or SCANS metadata.")
    parser.add_argument(
        "--cytoscape-network",
        type=Path,
        action="append",
        help=(
            "Cytoscape/GNPS network export from either FBMN or IIMN/IIN. "
            "Supports edge table CSV/TSV, .graphml, .xgmml, .xml, and .cys. "
            "May be used more than once."
        ),
    )
    parser.add_argument(
        "--cytoscape-network-kind",
        choices=("auto", "fbmn", "iimn", "generic"),
        default="auto",
        help=(
            "How to interpret --cytoscape-network. auto infers FBMN spectral-network "
            "vs IIMN/IIN ion-identity evidence from file names and edge attributes."
        ),
    )
    parser.add_argument(
        "--network-edges",
        type=Path,
        help="Optional explicit FBMN spectral-network edge table CSV/TSV or GNPS/Cytoscape .graphml/.xgmml/.cys file.",
    )
    parser.add_argument(
        "--iimn-edges",
        type=Path,
        help="Optional explicit IIMN/IIN ion-identity edge table CSV/TSV or GNPS/Cytoscape .graphml/.xgmml/.cys file.",
    )
    parser.add_argument("--custom-losses", type=Path, help="Optional CSV/TSV/JSON neutral loss rule file.")
    parser.add_argument("--no-default-losses", action="store_true", help="Use only custom loss rules.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        help=(
            "Output directory. If omitted, the output folder uses the first input "
            "Cytoscape/GNPS network file name, without the file extension."
        ),
    )
    parser.add_argument(
        "--ion-mode",
        choices=("auto", "positive", "negative", "both"),
        default="auto",
        help=(
            "Ionization mode. In auto mode, the program infers positive/negative "
            "from file paths, feature table IonMode/Adduct/charge columns, or MGF metadata."
        ),
    )

    parser.add_argument("--id-column", help="Feature id column name if auto detection fails.")
    parser.add_argument("--mz-column", help="m/z column name if auto detection fails.")
    parser.add_argument("--rt-column", help="RT column name if auto detection fails.")
    parser.add_argument("--area-columns", help="Comma-separated abundance columns. Auto-detected by default.")
    parser.add_argument("--rt-unit", choices=("auto", "min", "sec"), default="auto", help="RT unit in feature table.")

    parser.add_argument("--min-mass-diff", type=float, default=5.0, help="Minimum parent-fragment m/z gap.")
    parser.add_argument("--max-mass-diff", type=float, default=500.0, help="Maximum parent-fragment m/z gap.")
    parser.add_argument("--mass-tolerance-da", type=float, default=0.02, help="Neutral loss absolute tolerance.")
    parser.add_argument("--mass-tolerance-ppm", type=float, default=10.0, help="Neutral loss ppm tolerance.")
    parser.add_argument("--candidate-rt-sec", type=float, default=30.0, help="RT search window for candidate pairs.")
    parser.add_argument("--rt-window-sec", type=float, default=12.0, help="Medium RT co-elution evidence window.")
    parser.add_argument("--strict-rt-sec", type=float, default=5.0, help="Strong RT co-elution evidence window.")

    parser.add_argument("--max-fragment-parent-ratio", type=float, default=1.5, help="Weak area-ratio support threshold.")
    parser.add_argument("--strong-area-ratio", type=float, default=0.5, help="Strong area-ratio support threshold.")
    parser.add_argument("--min-area-correlation", type=float, default=0.60, help="Weak sample-wise area correlation.")
    parser.add_argument("--strong-area-correlation", type=float, default=0.85, help="Strong sample-wise area correlation.")

    parser.add_argument("--msms-tolerance-da", type=float, default=0.02, help="Fragment peak matching tolerance.")
    parser.add_argument("--weak-msms-similarity", type=float, default=0.35, help="Weak MS/MS evidence threshold.")
    parser.add_argument("--min-msms-similarity", type=float, default=0.55, help="Medium MS/MS evidence threshold.")
    parser.add_argument("--strong-msms-similarity", type=float, default=0.75, help="Strong MS/MS evidence threshold.")
    parser.add_argument("--top-n-peaks", type=int, default=80, help="Use top N peaks per spectrum; <=0 means all.")
    parser.add_argument(
        "--min-relative-peak-intensity",
        type=float,
        default=0.0,
        help="Drop MGF peaks below this fraction of base peak intensity.",
    )

    parser.add_argument("--min-report-score", type=float, default=5.0, help="Minimum score to include in reports.")
    parser.add_argument(
        "--max-parents-per-fragment",
        type=int,
        default=1,
        help="Keep top N parent assignments per suspected fragment; <=0 keeps all.",
    )
    parser.add_argument("--write-xlsx", action="store_true", help="Also write XLSX if openpyxl is installed.")
    return parser


def validate_args(args: argparse.Namespace) -> None:
    if args.rt_window_sec > args.candidate_rt_sec:
        raise ValueError("--rt-window-sec cannot exceed --candidate-rt-sec")
    if args.strict_rt_sec > args.rt_window_sec:
        raise ValueError("--strict-rt-sec cannot exceed --rt-window-sec")
    if args.strong_area_ratio > args.max_fragment_parent_ratio:
        raise ValueError("--strong-area-ratio cannot exceed --max-fragment-parent-ratio")
    if args.strong_area_correlation < args.min_area_correlation:
        raise ValueError("--strong-area-correlation cannot be lower than --min-area-correlation")
    if args.strong_msms_similarity < args.min_msms_similarity:
        raise ValueError("--strong-msms-similarity cannot be lower than --min-msms-similarity")
    if args.min_msms_similarity < args.weak_msms_similarity:
        raise ValueError("--min-msms-similarity cannot be lower than --weak-msms-similarity")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        validate_args(args)
        spectra = parse_mgf(args.mgf)
        features, feature_info = load_features(
            args.feature_table,
            spectra,
            id_column=args.id_column,
            mz_column=args.mz_column,
            rt_column=args.rt_column,
            area_columns=args.area_columns,
            rt_unit=args.rt_unit,
        )
        resolved_ion_mode, ion_mode_evidence = resolve_ion_mode(
            args.ion_mode,
            feature_info,
            spectra,
            [
                args.feature_table,
                args.mgf,
                args.network_edges,
                args.iimn_edges,
                *(args.cytoscape_network or []),
            ],
        )
        args.effective_ion_mode = resolved_ion_mode
        args.ion_mode_evidence = "; ".join(ion_mode_evidence)
        feature_info["effective_ion_mode"] = resolved_ion_mode
        feature_info["ion_mode_evidence"] = ion_mode_evidence
        losses = load_loss_rules(args.custom_losses, args.no_default_losses)
        fbmn_edges, iimn_edges, cytoscape_edges, cytoscape_notes = load_network_inputs(args)
        feature_info["cytoscape_network_inputs"] = cytoscape_notes
        results = evaluate_candidates(features, losses, fbmn_edges, iimn_edges, cytoscape_edges, args)

        args.out_dir = resolve_output_dir(args)
        feature_info["output_directory"] = str(args.out_dir)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = args.out_dir / output_file_name(
            args, resolved_ion_mode, "insource_fragment_candidates_report", "csv"
        )
        md_path = args.out_dir / output_file_name(
            args, resolved_ion_mode, "insource_fragment_candidates_report", "md"
        )
        json_path = args.out_dir / output_file_name(
            args, resolved_ion_mode, "insource_fragment_candidates_summary", "json"
        )
        node_path = args.out_dir / output_file_name(
            args, resolved_ion_mode, "insource_fragment_node_reclassification", "csv"
        )

        write_csv_report(results, csv_path)
        write_node_reclassification(results, node_path)
        write_markdown_report(
            results,
            md_path,
            feature_count=len(features),
            spectra_count=len(spectra),
            fbmn_edge_count=len(fbmn_edges),
            iimn_edge_count=len(iimn_edges),
            cytoscape_edge_count=len(cytoscape_edges),
            feature_info=feature_info,
            args=args,
        )
        write_json_summary(results, json_path, feature_info, args)
        xlsx_warning = None
        if args.write_xlsx:
            xlsx_warning = maybe_write_xlsx(
                results,
                args.out_dir
                / output_file_name(args, resolved_ion_mode, "insource_fragment_candidates_report", "xlsx"),
            )

    except Exception as exc:  # pragma: no cover - CLI guard
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    counts = Counter(result.confidence for result in results)
    print("ISF-ReClass in-source fragment candidate annotation finished.")
    print(f"Ion mode: {getattr(args, 'effective_ion_mode', 'unknown')} (requested: {args.ion_mode})")
    print(f"Features: {len(features)} | Spectra: {len(spectra)} | Candidates: {len(results)}")
    print(
        "Network edges: "
        f"FBMN={len(fbmn_edges)} | IIMN/IIN={len(iimn_edges)} | Cytoscape-generic={len(cytoscape_edges)}"
    )
    print(
        "Confidence counts: "
        f"high={counts.get('high', 0)}, "
        f"medium={counts.get('medium', 0)}, "
        f"low={counts.get('low', 0)}"
    )
    print(f"Report CSV: {csv_path}")
    print(f"Report Markdown: {md_path}")
    print(f"Node reclassification: {node_path}")
    if xlsx_warning:
        print(f"WARNING: {xlsx_warning}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


