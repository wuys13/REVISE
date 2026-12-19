"""Application YAML loading and compilation.

This module deliberately stops at a validated, resolved application
configuration. Runtime mapping is package-owned; the source entrypoint keeps
the user-facing load, preprocess, reconstruct, and publication flow visible.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from hashlib import sha256
import importlib.resources as resources
import math
from pathlib import Path
from typing import Any, Mapping
import unicodedata

import yaml

from revise.config.authority import ENGINE_DEFAULTS
from revise.utils.labels import normalize_cell_type_label


class ApplicationConfigError(ValueError):
    """Raised when an application YAML cannot be used."""


@dataclass(frozen=True)
class ApplicationConfigSource:
    label: str
    payload: bytes
    path: Path | None


@dataclass(frozen=True)
class ApplicationConfig:
    config_path: Path | None
    config_sha256: str
    config_source: str
    declared_root: str
    resolved_root: Path
    cwd: Path
    svc_type: str
    mode: str | None
    st_path: Path
    reference_path: Path
    st_format: str
    spatialdata_table: str | None
    spatialdata_element: str | None
    reference_filter_column: str | None
    reference_filter_value: str | None
    spatial_min_transcript_counts: int | None
    spatial_min_counts: int | None
    spatial_min_cell_counts: int
    reference_min_transcript_counts: int | None
    reference_min_genes: int | None
    reference_min_cell_counts: int
    broad_column: str
    subtype_column: str | None
    select_cell_type: str | None
    local_refinement_strength: float | None
    local_refinement_alpha: float | None
    local_refinement_resolutions: tuple[float, ...] | None
    local_refinement_graph_method: str | None
    local_refinement_graph_alpha: float | None
    local_refinement_graph_n_neighbors: int | None
    local_refinement_graph_exp_neighbors: int | None
    local_refinement_graph_spatial_neighbors: int | None
    ot_method: str | None
    sr_cell_count_method: str | None
    pm_on_cell_path: Path | None
    output_root: Path
    output_dir: Path
    output_name: str | None
    seed: int | None
    ist_mapping: str = "paired"
    ist_mapping_explicit: bool = False
    delivery_sample_id: str | None = None
    delivery_coordinates: dict[str, Any] | None = None
    reference_preparation: dict[str, Any] | None = None
    ist_ot: dict[str, Any] | None = None
    st_expression: dict[str, str] | None = None
    reference_expression: dict[str, str] | None = None
    include_cell_types: tuple[str, ...] | None = None
    local_refinement_selection: str | None = None
    local_refinement_min_donors: int | None = None
    local_refinement_unrefined_types: str | None = None
    exclude_cell_types: tuple[str, ...] | None = None
    sst_out_of_spot: bool = False

    @property
    def source_path(self) -> str:
        return self.config_source

    @property
    def resolved_inputs(self) -> dict[str, str]:
        paths = {
            "st": str(self.st_path),
            "reference": str(self.reference_path),
            "output_dir": str(self.output_dir),
        }
        if self.pm_on_cell_path is not None:
            paths["pm_on_cell"] = str(self.pm_on_cell_path)
        return paths


def _compile_engine_config(
    config: ApplicationConfig,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Translate a compiled Application YAML into engine configuration sections."""
    runtime = {"seed": config.seed} if config.seed is not None else {}
    io = {
        "st_path": str(config.st_path),
        "sc_ref_path": str(config.reference_path),
        "pm_on_cell_path": str(config.pm_on_cell_path) if config.pm_on_cell_path else "",
        "output_root": str(config.output_dir),
        "sample_name": config.svc_type,
        "patient_key": "",
        "save_outputs": False,
        "input_format": config.st_format,
        "data_root": "",
        "st_file": "",
        "sc_ref_file": "",
    }
    if config.st_format in {"spatialdata", "auto"}:
        io["spatialdata_path"] = str(config.st_path)
        if config.spatialdata_table is not None:
            io["spatialdata_table"] = config.spatialdata_table
        if config.spatialdata_element is not None:
            io["spatialdata_spatial_element"] = config.spatialdata_element

    algorithm: dict[str, Any] = {"columns": {"cell_type_col": config.broad_column}}
    if config.subtype_column is not None:
        algorithm["columns"]["sub_cell_type_col"] = config.subtype_column
    if config.select_cell_type is not None:
        algorithm["sc"] = {"select_ct": config.select_cell_type}
    if config.include_cell_types is not None:
        algorithm.setdefault("sc", {})["include_cell_types"] = list(config.include_cell_types)
    if config.exclude_cell_types is not None:
        algorithm.setdefault("sc", {})["exclude_cell_types"] = list(config.exclude_cell_types)
    if config.local_refinement_strength is not None:
        algorithm["local_refinement"] = {"strength": config.local_refinement_strength}
    if config.local_refinement_alpha is not None:
        algorithm["graph"] = {"alpha": config.local_refinement_alpha}
    if config.local_refinement_resolutions is not None:
        algorithm.setdefault("sc", {})["resolutions"] = list(config.local_refinement_resolutions)
    if config.local_refinement_selection is not None:
        algorithm.setdefault("sc", {})["selection"] = config.local_refinement_selection
    if config.local_refinement_min_donors is not None:
        algorithm.setdefault("sc", {})["min_donors"] = config.local_refinement_min_donors
    if config.local_refinement_unrefined_types is not None:
        algorithm.setdefault("sc", {})["unrefined_types"] = config.local_refinement_unrefined_types
    if config.local_refinement_graph_method is not None:
        algorithm["graph"] = {
            "method": config.local_refinement_graph_method,
            "alpha": config.local_refinement_graph_alpha,
            "n_neighbors": config.local_refinement_graph_n_neighbors,
            "exp_neighbors": config.local_refinement_graph_exp_neighbors,
            "spatial_neighbors": config.local_refinement_graph_spatial_neighbors,
        }
    if config.ot_method is not None:
        algorithm["ot"] = {
            "ga": {"solver": config.ot_method},
            "lr": {"solver": config.ot_method},
        }
    if getattr(config, "sst_out_of_spot", False):
        algorithm.setdefault("sc", {})["sst_out_of_spot"] = True
    return runtime, io, algorithm


_OFFICIAL_TEMPLATES = frozenset(
    {
        "VisiumHD.yaml",
        "Xenium.yaml",
        "Visium.yaml",
    }
)
_TOP_LEVEL_KEYS = {
    "schema_version",
    "application",
    "paths",
    "algorithm",
    "inputs",
    "preprocessing",
    "global_anchoring",
    "local_refinement",
    "output",
    "execution",
    "delivery",
}
_OPTIONAL_TOP_LEVEL_KEYS = {"delivery"}
_SVC_TYPES = {"sp-SVC", "sc-SVC"}
_SC_SVC_MODES = {"cluster", "sr"}
_ST_FORMATS = {"h5ad", "spatialdata", "auto"}
_SR_CELL_COUNT_METHODS = {"transcript_heuristic", "cyto_linear_v1"}
_ALL_CELL_TYPES = {"", "all", "*", "__all__", "all_cell_types"}
_MIGRATION_MESSAGES = {
    "local_refinement.match_spot_sum": (
        "delete this key; sST now always applies parent-spot per-gene correction "
        "and no longer supports final per-generated-cell scaling to 10,000"
    ),
    "application.sample_name": "use output.name",
    "inputs.mode": "Application now accepts exact inputs.*.path fields",
    "inputs.data_root": "use inputs.st.path and inputs.reference.path",
    "inputs.st.file": "use inputs.st.path",
    "inputs.reference.file": "use inputs.reference.path",
    "inputs.reference.patient_key": "prepare the reference before running",
    "output.path": "use output.dir and output.name",
}


def _mapping(value: Any, field: str) -> dict[str, Any]:
    if not isinstance(value, Mapping):
        raise ApplicationConfigError(f"{field} must be a mapping")
    return dict(value)


def _reject_unknown(mapping: Mapping[str, Any], allowed: set[str], field: str) -> None:
    unknown = sorted(set(mapping) - allowed)
    if unknown:
        first = f"{field}.{unknown[0]}"
        migration = _MIGRATION_MESSAGES.get(first)
        if migration:
            raise ApplicationConfigError(f"{first} was removed; {migration}")
        raise ApplicationConfigError(
            f"{field} contains unknown field(s): {', '.join(unknown)}"
        )


def _required(mapping: Mapping[str, Any], key: str, field: str) -> Any:
    if key not in mapping:
        raise ApplicationConfigError(f"{field}.{key} is required")
    return mapping[key]


def _string(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ApplicationConfigError(f"{field} must be a non-empty string")
    return value.strip()


def _optional_string(value: Any, field: str) -> str | None:
    if value is None:
        return None
    return _string(value, field)


def _concrete_cell_type(value: Any, field: str) -> str:
    if not isinstance(value, str):
        raise ApplicationConfigError(
            f"{field} must name one concrete broad cell type safe for an output directory"
        )
    raw_selected = value.strip()
    selected = normalize_cell_type_label(value)
    if (
        not raw_selected
        or raw_selected.lower() in _ALL_CELL_TYPES
        or "*" in raw_selected
        or raw_selected in {".", ".."}
        or any(part in {".", ".."} for part in raw_selected.split("/"))
        or "\\" in raw_selected
        or any(unicodedata.category(character) == "Cc" for character in value)
    ):
        raise ApplicationConfigError(
            f"{field} must name one concrete broad cell type safe for an output directory"
        )
    return selected


def _optional_cell_types_tuple(value: Any, field: str) -> tuple[str, ...] | None:
    if value is None:
        return None
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, (list, tuple)):
        raise ApplicationConfigError(f"{field} must be a list of cell type strings or null")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise ApplicationConfigError(f"{field} entries must be non-empty strings")
        cleaned = item.strip()
        if cleaned not in result:
            result.append(cleaned)
    return tuple(result)


def _number(value: Any, field: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ApplicationConfigError(f"{field} must be a finite number")
    result = float(value)
    if not math.isfinite(result) or result < 0.0:
        raise ApplicationConfigError(f"{field} must be a finite non-negative number")
    return result


def _count(value: Any, field: str, *, optional: bool = False) -> int | None:
    if value is None and optional:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ApplicationConfigError(f"{field} must be a non-negative integer")
    return value


def _delivery(document: Mapping[str, Any]) -> tuple[str | None, dict[str, Any] | None]:
    if "delivery" not in document:
        return None, None
    delivery = _mapping(document["delivery"], "delivery")
    _reject_unknown(delivery, {"sample_id", "coordinates"}, "delivery")
    sample_id = _optional_string(delivery.get("sample_id"), "delivery.sample_id")
    if sample_id is not None:
        path = Path(sample_id)
        if (
            path.is_absolute()
            or "\\" in sample_id
            or any(part in {"", ".", ".."} for part in path.parts)
            or path.as_posix() != sample_id
        ):
            raise ApplicationConfigError(
                "delivery.sample_id must be a normalized relative hierarchical ID"
            )

    raw_coordinates = delivery.get("coordinates")
    if raw_coordinates is None:
        return sample_id, None
    coordinates = _mapping(raw_coordinates, "delivery.coordinates")
    _reject_unknown(
        coordinates,
        {"key", "unit", "microns_per_coordinate"},
        "delivery.coordinates",
    )
    result: dict[str, Any] = {}
    if "key" in coordinates:
        result["key"] = _string(
            coordinates["key"], "delivery.coordinates.key"
        )
    if "unit" in coordinates:
        unit = _string(coordinates["unit"], "delivery.coordinates.unit")
        if unit not in {"um", "micron", "pixel", "unknown"}:
            raise ApplicationConfigError(
                "delivery.coordinates.unit must be um, micron, pixel, or unknown"
            )
        result["unit"] = "micron" if unit == "um" else unit
    if coordinates.get("microns_per_coordinate") is not None:
        scale = _number(
            coordinates["microns_per_coordinate"],
            "delivery.coordinates.microns_per_coordinate",
        )
        if scale <= 0:
            raise ApplicationConfigError(
                "delivery.coordinates.microns_per_coordinate must be positive"
            )
        unit = result.get("unit")
        if unit is None:
            raise ApplicationConfigError(
                "delivery.coordinates.unit is required with microns_per_coordinate"
            )
        if unit == "micron" and scale != 1.0:
            raise ApplicationConfigError(
                "micron coordinates require microns_per_coordinate=1"
            )
        if unit == "unknown":
            raise ApplicationConfigError(
                "unknown coordinate units cannot declare microns_per_coordinate"
            )
        result["microns_per_coordinate"] = scale
    elif result.get("unit") == "micron":
        result["microns_per_coordinate"] = 1.0
    return sample_id, result


def _root_dir(value: Any, *, cwd: Path) -> tuple[str, Path]:
    if not isinstance(value, str) or not value or value != value.strip():
        raise ApplicationConfigError(
            "paths.root_dir must be literal . or an existing absolute directory"
        )
    if value == ".":
        return value, cwd
    path = Path(value)
    if not path.is_absolute() or not path.exists() or not path.is_dir():
        raise ApplicationConfigError(
            "paths.root_dir must be literal . or an existing absolute directory"
        )
    return value, path.resolve()


def _relative_child(root: Path, value: Any, field: str) -> Path:
    if not isinstance(value, str) or not value or value != value.strip():
        raise ApplicationConfigError(
            f"{field} must be a non-empty relative path under paths.root_dir"
        )
    child = Path(value)
    if child.is_absolute() or ".." in child.parts:
        raise ApplicationConfigError(f"{field} must be relative to paths.root_dir")
    return root / child


def _parse_st(inputs: Mapping[str, Any], *, root: Path):
    st = _mapping(_required(inputs, "st", "inputs"), "inputs.st")
    _reject_unknown(st, {"path", "format", "spatialdata", "expression"}, "inputs.st")
    path = _relative_child(root, _required(st, "path", "inputs.st"), "inputs.st.path")
    st_format = _string(_required(st, "format", "inputs.st"), "inputs.st.format").lower()
    if st_format not in _ST_FORMATS:
        raise ApplicationConfigError("inputs.st.format must be one of: h5ad, spatialdata, auto")
    table = element = None
    if "spatialdata" in st:
        if st_format == "h5ad":
            raise ApplicationConfigError(
                "inputs.st.spatialdata is not allowed when inputs.st.format is h5ad"
            )
        spatialdata = _mapping(st["spatialdata"], "inputs.st.spatialdata")
        _reject_unknown(spatialdata, {"table", "element"}, "inputs.st.spatialdata")
        table = _optional_string(spatialdata.get("table"), "inputs.st.spatialdata.table")
        element = _optional_string(spatialdata.get("element"), "inputs.st.spatialdata.element")
    return path, st_format, table, element


def _parse_reference(
    inputs: Mapping[str, Any],
    *,
    root: Path,
) -> tuple[Path, str | None, str | None]:
    reference = _mapping(_required(inputs, "reference", "inputs"), "inputs.reference")
    _reject_unknown(
        reference,
        {"path", "format", "filter_column", "filter_value", "expression"},
        "inputs.reference",
    )
    path = _relative_child(root, _required(reference, "path", "inputs.reference"), "inputs.reference.path")
    if _string(_required(reference, "format", "inputs.reference"), "inputs.reference.format").lower() != "h5ad":
        raise ApplicationConfigError("inputs.reference.format must be h5ad")
    filter_column = _optional_string(
        reference.get("filter_column"),
        "inputs.reference.filter_column",
    )
    filter_value = _optional_string(
        reference.get("filter_value"),
        "inputs.reference.filter_value",
    )
    if (filter_column is None) != (filter_value is None):
        raise ApplicationConfigError(
            "inputs.reference.filter_column and filter_value must be supplied together"
        )
    return path, filter_column, filter_value


def _canonical_template_name(value: str) -> str | None:
    path = Path(value)
    if path.is_absolute():
        return None
    parts = path.parts
    if len(parts) == 1 and parts[0] in _OFFICIAL_TEMPLATES:
        return parts[0]
    if len(parts) == 3 and parts[:2] == ("configs", "application"):
        if parts[2] in _OFFICIAL_TEMPLATES:
            return parts[2]
    return None


def _local_source(path: Path) -> ApplicationConfigSource:
    resolved = path.expanduser().resolve()
    try:
        payload = resolved.read_bytes()
    except OSError as exc:
        raise ApplicationConfigError(f"Cannot read application config {resolved}: {exc}") from exc
    return ApplicationConfigSource(str(resolved), payload, resolved)


def resolve_application_source(config: str | Path) -> ApplicationConfigSource:
    """Use an existing file first, then only the three official templates."""
    value = str(config)
    path = Path(value).expanduser()
    if path.exists():
        if not path.is_file():
            raise ApplicationConfigError(f"Cannot read application config {path}: not a file")
        return _local_source(path)
    template_name = _canonical_template_name(value)
    if template_name is None:
        raise ApplicationConfigError(f"Cannot read application config {path}: file does not exist")
    if Path(value).parts == (template_name,):
        mirror = Path.cwd() / "configs" / "application" / template_name
        if mirror.is_file():
            return _local_source(mirror)
    try:
        payload = resources.files("revise.application").joinpath("templates", template_name).read_bytes()
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        raise ApplicationConfigError(
            f"Cannot read packaged application template {template_name}: {exc}"
        ) from exc
    return ApplicationConfigSource(
        f"package:revise.application.templates/{template_name}", payload, None
    )


def load_application_yaml(config: str | Path) -> tuple[ApplicationConfigSource, dict[str, Any]]:
    source = resolve_application_source(config)
    try:
        raw = yaml.safe_load(source.payload)
    except yaml.YAMLError as exc:
        raise ApplicationConfigError(f"Invalid application YAML {source.label}: {exc}") from exc
    document = _mapping(raw, "application config")
    if "schema_version" not in document and any(
        key in document for key in ("version", "defaults", "router", "profiles")
    ):
        raise ApplicationConfigError(
            "--config requires an application YAML; the engine config is internally managed"
        )
    return source, document


def compile_application_config(
    document: Mapping[str, Any],
    *,
    source: ApplicationConfigSource,
    cwd: Path | None = None,
    reference_override: Path | None = None,
) -> ApplicationConfig:
    """Validate one Application YAML document."""
    cwd = (cwd or Path.cwd()).resolve()
    document = _mapping(document, "application config")
    _reject_unknown(document, _TOP_LEVEL_KEYS, "application config")
    missing = sorted((_TOP_LEVEL_KEYS - _OPTIONAL_TOP_LEVEL_KEYS) - set(document))
    if missing:
        raise ApplicationConfigError(
            f"application config is missing required field(s): {', '.join(missing)}"
        )
    if document["schema_version"] != 1:
        raise ApplicationConfigError("schema_version must be 1")

    delivery_sample_id, delivery_coordinates = _delivery(document)

    application = _mapping(document["application"], "application")
    _reject_unknown(application, {"svc_type", "mode"}, "application")
    svc_type = _string(_required(application, "svc_type", "application"), "application.svc_type")
    if svc_type == "sc-SVC-sr":
        raise ApplicationConfigError(
            "application.svc_type sc-SVC-sr was removed; use sc-SVC with application.mode: sr"
        )
    if svc_type not in _SVC_TYPES:
        raise ApplicationConfigError("application.svc_type must be one of: sp-SVC, sc-SVC")
    mode = _optional_string(application.get("mode"), "application.mode")
    if svc_type == "sc-SVC":
        if mode is None:
            raise ApplicationConfigError(
                "application.mode is required for sc-SVC; use cluster or sr"
            )
        if mode not in _SC_SVC_MODES:
            raise ApplicationConfigError(
                "application.mode must be one of: cluster, sr"
            )
    elif mode is not None:
        raise ApplicationConfigError("application.mode is only valid for sc-SVC")

    paths = _mapping(document["paths"], "paths")
    _reject_unknown(paths, {"root_dir"}, "paths")
    declared_root, resolved_root = _root_dir(_required(paths, "root_dir", "paths"), cwd=cwd)

    algorithm = _mapping(document["algorithm"], "algorithm")
    if "base_config" in algorithm:
        raise ApplicationConfigError("algorithm.base_config is not public; the engine config is internally managed")
    _reject_unknown(
        algorithm,
        {"ot_method", "sr_cell_count_method", "sst_out_of_spot"},
        "algorithm",
    )
    raw_ot_method = algorithm.get("ot_method")
    if raw_ot_method is None and svc_type == "sc-SVC" and mode == "sr":
        raw_ot_method = "tacco"
    ot_method = _optional_string(
        raw_ot_method,
        "algorithm.ot_method",
    )
    if ot_method is not None and ot_method not in {"pot", "tacco"}:
        raise ApplicationConfigError("algorithm.ot_method must be pot or tacco")
    if "sr_cell_count_method" in algorithm and not (
        svc_type == "sc-SVC" and mode == "sr"
    ):
        raise ApplicationConfigError(
            "algorithm.sr_cell_count_method is only valid for sc-SVC sr mode"
        )
    sr_cell_count_method = None
    if svc_type == "sc-SVC" and mode == "sr":
        sr_cell_count_method = _string(
            algorithm.get("sr_cell_count_method", "cyto_linear_v1"),
            "algorithm.sr_cell_count_method",
        )
        if sr_cell_count_method not in _SR_CELL_COUNT_METHODS:
            raise ApplicationConfigError(
                "algorithm.sr_cell_count_method must be one of: "
                "transcript_heuristic, cyto_linear_v1"
            )
    sst_out_of_spot = algorithm.get("sst_out_of_spot", False)
    if not isinstance(sst_out_of_spot, bool):
        raise ApplicationConfigError("algorithm.sst_out_of_spot must be true or false")
    if sst_out_of_spot and not (svc_type == "sc-SVC" and mode == "sr"):
        raise ApplicationConfigError("algorithm.sst_out_of_spot is only valid for sc-SVC sr mode")

    inputs = _mapping(document["inputs"], "inputs")
    _reject_unknown(inputs, {"st", "reference", "pm_on_cell"}, "inputs")
    st_path, st_format, table, element = _parse_st(inputs, root=resolved_root)
    from .expression import parse_expression_declaration
    st_expression = parse_expression_declaration(
        inputs["st"].get("expression"), "inputs.st.expression"
    )
    reference_expression = None
    if reference_override is None:
        reference_path, reference_filter_column, reference_filter_value = _parse_reference(
            inputs,
            root=resolved_root,
        )
        reference_expression = parse_expression_declaration(
            inputs["reference"].get("expression"), "inputs.reference.expression"
        )
    else:
        reference_path = Path(reference_override).resolve()
        if reference_path.suffix.lower() != ".h5ad" or not reference_path.is_file():
            raise ApplicationConfigError(
                "reference override must be an existing H5AD file"
            )
        reference_filter_column = reference_filter_value = None
    pm_path = None
    if "pm_on_cell" in inputs:
        if mode != "sr":
            raise ApplicationConfigError("inputs.pm_on_cell is only allowed for sc-SVC sr mode")
        pm = _mapping(inputs["pm_on_cell"], "inputs.pm_on_cell")
        _reject_unknown(pm, {"path"}, "inputs.pm_on_cell")
        pm_path = _relative_child(resolved_root, _required(pm, "path", "inputs.pm_on_cell"), "inputs.pm_on_cell.path")

    preprocessing = _mapping(document["preprocessing"], "preprocessing")
    _reject_unknown(preprocessing, {"spatial", "reference"}, "preprocessing")
    spatial_preprocessing = _mapping(
        _required(preprocessing, "spatial", "preprocessing"),
        "preprocessing.spatial",
    )
    _reject_unknown(
        spatial_preprocessing,
        {"min_transcript_counts", "min_counts", "min_cell_counts"},
        "preprocessing.spatial",
    )
    spatial_min_transcript_counts = _count(
        _required(
            spatial_preprocessing,
            "min_transcript_counts",
            "preprocessing.spatial",
        ),
        "preprocessing.spatial.min_transcript_counts",
        optional=True,
    )
    spatial_min_cell_counts = _count(
        _required(spatial_preprocessing, "min_cell_counts", "preprocessing.spatial"),
        "preprocessing.spatial.min_cell_counts",
    )
    spatial_min_counts = _count(
        spatial_preprocessing.get("min_counts"),
        "preprocessing.spatial.min_counts",
        optional=True,
    )
    reference_preprocessing = _mapping(
        _required(preprocessing, "reference", "preprocessing"),
        "preprocessing.reference",
    )
    _reject_unknown(
        reference_preprocessing,
        {"min_transcript_counts", "min_genes", "min_cell_counts"},
        "preprocessing.reference",
    )
    reference_min_transcript_counts = _count(
        _required(
            reference_preprocessing,
            "min_transcript_counts",
            "preprocessing.reference",
        ),
        "preprocessing.reference.min_transcript_counts",
        optional=True,
    )
    reference_min_cell_counts = _count(
        _required(
            reference_preprocessing,
            "min_cell_counts",
            "preprocessing.reference",
        ),
        "preprocessing.reference.min_cell_counts",
    )
    reference_min_genes = _count(
        reference_preprocessing.get("min_genes"),
        "preprocessing.reference.min_genes",
        optional=True,
    )

    anchoring = _mapping(document["global_anchoring"], "global_anchoring")
    _reject_unknown(anchoring, {"broad_column"}, "global_anchoring")
    broad_column = _string(_required(anchoring, "broad_column", "global_anchoring"), "global_anchoring.broad_column")

    refinement = _mapping(document["local_refinement"], "local_refinement")
    subtype = select = strength = alpha = resolutions = None
    graph_method = graph_alpha = graph_n_neighbors = None
    graph_exp_neighbors = graph_spatial_neighbors = None
    lr_include = lr_exclude = lr_mapping = None
    lr_selection = lr_min_donors = lr_unrefined = None
    if mode == "cluster":
        _reject_unknown(
            refinement,
            {
                "subtype_column",
                "select_cell_type",
                "include_cell_types",
                "exclude_cell_types",
                "cell_types",
                "mapping",
                "ist_mapping",
                "alpha",
                "resolutions",
                "selection",
                "min_donors",
                "unrefined_types",
            },
            "local_refinement",
        )
        if "selection" in refinement:
            lr_selection = _string(refinement["selection"], "local_refinement.selection")
            if lr_selection not in {"align", "align_gain"}:
                raise ApplicationConfigError("local_refinement.selection must be align or align_gain")
        if "min_donors" in refinement:
            lr_min_donors = refinement["min_donors"]
            if isinstance(lr_min_donors, bool) or not isinstance(lr_min_donors, int) or lr_min_donors < 0:
                raise ApplicationConfigError("local_refinement.min_donors must be a non-negative integer")
        if "unrefined_types" in refinement:
            lr_unrefined = _string(refinement["unrefined_types"], "local_refinement.unrefined_types")
            if lr_unrefined not in {"skip", "single_cluster"}:
                raise ApplicationConfigError("local_refinement.unrefined_types must be skip or single_cluster")
        subtype = _string(_required(refinement, "subtype_column", "local_refinement"), "local_refinement.subtype_column")
        if refinement.get("select_cell_type") is not None:
            select = _concrete_cell_type(
                refinement["select_cell_type"],
                "local_refinement.select_cell_type",
            )
        lr_include = _optional_cell_types_tuple(
            refinement.get("include_cell_types"), "local_refinement.include_cell_types"
        )
        lr_exclude = _optional_cell_types_tuple(
            refinement.get("exclude_cell_types"), "local_refinement.exclude_cell_types"
        )
        lr_mapping = _optional_string(
            refinement.get("mapping") or refinement.get("ist_mapping"),
            "local_refinement.mapping",
        )
        alpha = _number(
            _required(refinement, "alpha", "local_refinement"),
            "local_refinement.alpha",
        )
        raw_resolutions = _required(refinement, "resolutions", "local_refinement")
        if not isinstance(raw_resolutions, list) or not raw_resolutions:
            raise ApplicationConfigError("local_refinement.resolutions must be a non-empty list")
        resolutions = tuple(
            _number(value, "local_refinement.resolutions")
            for value in raw_resolutions
        )
    elif mode == "sr":
        _reject_unknown(
            refinement,
            {"strength", "graph"},
            "local_refinement",
        )
        if "strength" in refinement:
            strength = _number(refinement["strength"], "local_refinement.strength")
        if "graph" in refinement:
            graph = _mapping(refinement["graph"], "local_refinement.graph")
            _reject_unknown(
                graph,
                {"method", "alpha", "n_neighbors", "exp_neighbors", "spatial_neighbors"},
                "local_refinement.graph",
            )
            graph_method = _string(
                _required(graph, "method", "local_refinement.graph"),
                "local_refinement.graph.method",
            )
            graph_alpha = _number(
                _required(graph, "alpha", "local_refinement.graph"),
                "local_refinement.graph.alpha",
            )
            graph_n_neighbors = _count(
                _required(graph, "n_neighbors", "local_refinement.graph"),
                "local_refinement.graph.n_neighbors",
            )
            graph_exp_neighbors = _count(
                _required(graph, "exp_neighbors", "local_refinement.graph"),
                "local_refinement.graph.exp_neighbors",
            )
            graph_spatial_neighbors = _count(
                _required(graph, "spatial_neighbors", "local_refinement.graph"),
                "local_refinement.graph.spatial_neighbors",
            )
    else:
        _reject_unknown(refinement, {"strength"}, "local_refinement")
        if "strength" in refinement:
            strength = _number(refinement["strength"], "local_refinement.strength")

    output = _mapping(document["output"], "output")
    _reject_unknown(output, {"dir", "name", "ist_mapping", "ist_ot"}, "output")
    if "ist_mapping" in output and (svc_type != "sc-SVC" or mode != "cluster"):
        raise ApplicationConfigError("output.ist_mapping is only valid for sc-SVC cluster")
    ist_mapping_explicit = ("ist_mapping" in output) or (lr_mapping is not None)
    default_ist_mapping = (
        lr_mapping
        if lr_mapping is not None
        else ("random" if mode == "cluster" and select is None else "paired")
    )
    ist_mapping = _string(
        output.get("ist_mapping", default_ist_mapping), "output.ist_mapping"
    )
    if ist_mapping not in {"paired", "mean", "random", "within_cluster", "outside_cluster"}:
        raise ApplicationConfigError("output.ist_mapping must be paired, mean, random, within_cluster, or outside_cluster")
    ist_ot = None
    if "ist_ot" in output or ist_mapping in {"within_cluster", "outside_cluster"}:
        if mode != "cluster" or ist_mapping not in {"within_cluster", "outside_cluster"}:
            raise ApplicationConfigError("output.ist_ot requires within_cluster or outside_cluster")
        options = _mapping(output.get("ist_ot", {}), "output.ist_ot")
        _reject_unknown(options, {"spatial_weight", "max_cost_entries", "gene_block_size", "soft_rescue", "oversize_groups",
                                  "estimator", "temperature", "strength", "efficiency", "depth"}, "output.ist_ot")
        estimator = options.get("estimator", "ot")
        if estimator not in ("ot", "posterior"):
            raise ApplicationConfigError("output.ist_ot.estimator must be ot or posterior")
        posterior_keys = sorted(set(options) & {"temperature", "strength", "efficiency", "depth"})
        if estimator != "posterior" and posterior_keys:
            raise ApplicationConfigError(
                f"output.ist_ot.{posterior_keys[0]} requires output.ist_ot.estimator: posterior")
        if estimator == "posterior" and options.get("soft_rescue"):
            raise ApplicationConfigError("output.ist_ot.soft_rescue is not used by the posterior estimator")
        weight = _number(options.get("spatial_weight", 0.2), "output.ist_ot.spatial_weight")
        if weight > 1:
            raise ApplicationConfigError("output.ist_ot.spatial_weight must be between 0 and 1")
        ist_ot = {"spatial_weight": weight}
        if "soft_rescue" in options:
            if not isinstance(options["soft_rescue"], bool):
                raise ApplicationConfigError("output.ist_ot.soft_rescue requires a boolean")
            if options["soft_rescue"] and (ist_mapping != "within_cluster" or ot_method != "tacco"):
                raise ApplicationConfigError("soft_rescue requires TACCO and within_cluster")
            ist_ot["soft_rescue"] = options["soft_rescue"]
        if "oversize_groups" in options:
            if options["oversize_groups"] not in ("error", "split"):
                raise ApplicationConfigError("output.ist_ot.oversize_groups must be error or split")
            ist_ot["oversize_groups"] = options["oversize_groups"]
        for name, default in (("max_cost_entries", 2_000_000), ("gene_block_size", 256)):
            value = _count(options.get(name, default), f"output.ist_ot.{name}")
            if value < 1:
                raise ApplicationConfigError(f"output.ist_ot.{name} must be positive")
            ist_ot[name] = value
        if estimator == "posterior":
            from .ist_posterior import compile_posterior_options

            try:
                posterior = compile_posterior_options({key: options[key] for key in posterior_keys})
            except ValueError as error:
                raise ApplicationConfigError(f"output.ist_ot: {error}") from error
            ist_ot.update(posterior, estimator="posterior")
    if mode == "cluster" and select is None and ist_mapping == "paired":
        raise ApplicationConfigError(
            "output.ist_mapping=paired is unavailable for full-sample sc-SVC; "
            "use random or mean, or set local_refinement.select_cell_type for "
            "the legacy paired-carrier result"
        )
    output_root = _relative_child(resolved_root, _required(output, "dir", "output"), "output.dir")
    output_dir = (
        output_root / select
        if mode == "cluster" and select is not None
        else output_root
    )
    output_name = _optional_string(output.get("name"), "output.name")
    if output_name is not None:
        if output_name in {".", ".."} or "/" in output_name or "\\" in output_name:
            raise ApplicationConfigError("output.name must be a filename stem without separators")
        if output_name.endswith(".h5ad"):
            raise ApplicationConfigError("output.name must not include .h5ad")

    execution = _mapping(document["execution"], "execution")
    if "action" in execution:
        raise ApplicationConfigError("execution.action is not supported")
    _reject_unknown(execution, {"seed"}, "execution")
    seed = execution.get("seed", ENGINE_DEFAULTS["runtime"]["seed"])
    if seed is None:
        seed = ENGINE_DEFAULTS["runtime"]["seed"]
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ApplicationConfigError("execution.seed must be an integer")
    if not 0 <= seed <= 2**32 - 1:
        raise ApplicationConfigError("execution.seed must be between 0 and 4294967295")

    effective_include = lr_include
    effective_exclude = lr_exclude

    return ApplicationConfig(
        config_path=source.path,
        config_sha256=sha256(source.payload).hexdigest(),
        config_source=source.label,
        declared_root=declared_root,
        resolved_root=resolved_root,
        cwd=cwd,
        svc_type=svc_type,
        mode=mode,
        st_path=st_path,
        reference_path=reference_path,
        st_format=st_format,
        spatialdata_table=table,
        spatialdata_element=element,
        reference_filter_column=reference_filter_column,
        reference_filter_value=reference_filter_value,
        spatial_min_transcript_counts=spatial_min_transcript_counts,
        spatial_min_counts=spatial_min_counts,
        spatial_min_cell_counts=spatial_min_cell_counts,
        reference_min_transcript_counts=reference_min_transcript_counts,
        reference_min_genes=reference_min_genes,
        reference_min_cell_counts=reference_min_cell_counts,
        broad_column=broad_column,
        subtype_column=subtype,
        select_cell_type=select,
        local_refinement_strength=strength,
        local_refinement_alpha=alpha,
        local_refinement_resolutions=resolutions,
        local_refinement_graph_method=graph_method,
        local_refinement_graph_alpha=graph_alpha,
        local_refinement_graph_n_neighbors=graph_n_neighbors,
        local_refinement_graph_exp_neighbors=graph_exp_neighbors,
        local_refinement_graph_spatial_neighbors=graph_spatial_neighbors,
        ot_method=ot_method,
        sr_cell_count_method=sr_cell_count_method,
        sst_out_of_spot=sst_out_of_spot,
        pm_on_cell_path=pm_path,
        output_root=output_root,
        output_dir=output_dir,
        output_name=output_name,
        seed=seed,
        ist_mapping=ist_mapping,
        ist_mapping_explicit=ist_mapping_explicit,
        delivery_sample_id=delivery_sample_id,
        delivery_coordinates=delivery_coordinates,
        ist_ot=ist_ot,
        st_expression=st_expression,
        reference_expression=reference_expression,
        include_cell_types=effective_include,
        exclude_cell_types=effective_exclude,
        local_refinement_selection=lr_selection,
        local_refinement_min_donors=lr_min_donors,
        local_refinement_unrefined_types=lr_unrefined,
    )


def override_select_cell_type(
    config: ApplicationConfig,
    select_ct: str | None,
) -> ApplicationConfig:
    """Apply a cluster override and derive its output from the configured root."""
    if select_ct is None:
        return config
    if config.svc_type != "sc-SVC" or config.mode != "cluster":
        raise ApplicationConfigError(
            "--select-ct is only valid for sc-SVC cluster mode"
        )
    selected = _concrete_cell_type(select_ct, "--select-ct")
    changes: dict[str, Any] = {
        "select_cell_type": selected,
        "output_dir": config.output_root / selected,
    }
    if hasattr(config, "ist_mapping"):
        changes["ist_mapping"] = (
            config.ist_mapping
            if getattr(config, "ist_mapping_explicit", False)
            else "paired"
        )
    return replace(config, **changes)


__all__ = [
    "ApplicationConfig",
    "ApplicationConfigError",
    "ApplicationConfigSource",
    "compile_application_config",
    "load_application_yaml",
    "override_select_cell_type",
    "resolve_application_source",
]
