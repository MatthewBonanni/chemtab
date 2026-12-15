"""Mallard's table format (HDF5, version 1): writer, reader and an independent check.

The specification is Mallard's docs/design/table_format.md; check() implements its section 7 for the
fpv model with saghafian2015 thermodynamics, plus the consistency checks of mallard#1533 (progress
variable species in the block, C from the bounds equal to sum_k w_k Y_k, stream mass fractions summing
to one), the fpi model (fpv's axes and fields, LAMBDA the progress through one premixed flame at
each Z; model data flame and flammability, and the optional fields SL and DELTA_L on (Z, SZ);
mallard#1661), the heat-loss axis H_NORM of fpv and fpi (section 5.4, mallard#1904: a bounds axis of
the enthalpy H between SZ and LAMBDA, located from H_MIN and H_MAX on (Z, SZ); C_MIN and C_MAX on
(Z, SZ, H_NORM)), and the extension chemtab writes ahead of the format: a leading pressure axis P.
pending() names the extensions a table uses that Mallard does not run yet.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from numpy.typing import NDArray

from chemtab.table import Axis, Field, Provenance, Stream, Table

FORMAT = "mallard-table"
VERSION = 1
TRANSPORTS = ("unity-lewis", "mixture-averaged", "multicomponent")
TRANSFORMS = ("identity", "normalized-variance", "bounds", "log")
MODELS = ("fpv", "fpi")
RETIRED_MODELS = ("fpv-h",)
THERMODYNAMICS = ("saghafian2015",)
RESERVED_MODELS = ("fgm", "slfm")
FLAMES = ("free", "burner")
RESERVED_THERMODYNAMICS = ("low-mach",)
NAME = re.compile(r"[A-Z][A-Z0-9_]*\Z")
SHA256 = re.compile(r"[0-9a-f]{64}\Z")

FPV_AXES = (
    ("Z", "Z", "identity", None),
    ("SZ", "ZVAR", "normalized-variance", "Z"),
    ("LAMBDA", "C", "bounds", None),
)
FPV_H_AXES = (*FPV_AXES[:2], ("H_NORM", "H", "bounds", None), FPV_AXES[2])
ENTHALPY_BOUNDS = {"H_MIN": ("J kg-1", "mixture", "finite"), "H_MAX": ("J kg-1", "mixture", "finite")}

# name -> (units, axes: "all", "bounds" (all but LAMBDA) or "mixture" (through SZ), check)
CONTRACT: dict[str, tuple[str, str, str]] = {
    "C_MIN": ("1", "bounds", ">=0"),
    "C_MAX": ("1", "bounds", ">=0"),
    "OMEGA_C": ("kg m-3 s-1", "all", "finite"),
    "RHO0": ("kg m-3", "all", ">0"),
    "MU": ("Pa s", "all", ">0"),
    "KAPPA": ("W m-1 K-1", "all", ">0"),
    "CP": ("J kg-1 K-1", "all", ">0"),
    "T0": ("K", "all", ">0"),
    "E0": ("J kg-1", "all", "finite"),
    "R": ("J kg-1 K-1", "all", ">0"),
    "GAMMA0": ("1", "all", ">1"),
    "A_GAMMA": ("K-1", "all", "finite"),
}
OPTIONAL = {"HRR": ("W m-3", "all", "finite")}
FPI_OPTIONAL = {"SL": ("m s-1", "mixture", ">=0"), "DELTA_L": ("m", "mixture", ">0")}


def _strings(values: Any) -> list[str]:
    return [v.decode() if isinstance(v, bytes) else str(v) for v in np.atleast_1d(values)]


def _string_array(values: list[str]) -> Any:
    return np.array(values, dtype=h5py.string_dtype())


# ------------------------------------------------------------------ writer
def write(table: Table, path: str | Path, precision: str = "float64") -> None:
    """Write a table; fields in float64 or float32 (axes stay float64), unfiltered and contiguous."""
    dtype = {"float64": np.float64, "float32": np.float32}[precision]
    with h5py.File(path, "w") as f:
        f.attrs["format"] = FORMAT
        f.attrs["version"] = np.int64(VERSION)
        f.attrs["model"] = table.model
        f.attrs["thermodynamics"] = table.thermodynamics
        f.attrs["species"] = _string_array(table.species)
        f.attrs["axes"] = _string_array(list(table.axes))
        if table.pressure is not None:
            f.attrs["pressure"] = float(table.pressure)
        scales = {}
        for name, axis in table.axes.items():
            d = f.create_dataset(f"axes/{name}", data=np.asarray(axis.nodes, dtype=np.float64))
            d.attrs["units"] = axis.units
            d.attrs["quantity"] = axis.quantity
            d.attrs["transform"] = axis.transform
            if axis.of is not None:
                d.attrs["of"] = axis.of
            if axis.grid is not None:
                d.attrs["grid"] = axis.grid
                for k, v in axis.grid_parameters.items():
                    d.attrs[f"grid_{k}"] = float(v)
            d.make_scale(name)
            scales[name] = d
        for name, fld in table.fields.items():
            values = fld.values
            if values.dtype.kind == "f":
                values = np.asarray(values, dtype=dtype)
            d = f.create_dataset(f"fields/{name}", data=values)
            d.attrs["axes"] = _string_array(list(fld.axes))
            d.attrs["units"] = fld.units
            for i, a in enumerate(fld.axes):
                d.dims[i].attach_scale(scales[a])
        md = f.create_group("model_data")
        md.attrs["transport"] = table.transport
        md.attrs["stoichiometric_mixture_fraction"] = float(table.stoichiometric_mixture_fraction)
        if table.progress_adjustment > 0.0:
            md.attrs["progress_variable_adjustment"] = float(table.progress_adjustment)
        pv = md.create_group("progress_variable")
        for k, v in table.progress_variable.items():
            pv.attrs[k] = float(v)
        for sname, stream in table.streams.items():
            g = md.create_group(f"streams/{sname}")
            g.attrs["T"] = float(stream.T)
            y = g.create_group("Y")
            for k, v in stream.Y.items():
                y.attrs[k] = float(v)
        if table.pdf:
            g = md.create_group("pdf")
            for axis_name, pdf in table.pdf.items():
                g.attrs[axis_name] = pdf
        for key, value in table.model_data.items():
            md.attrs[key] = np.asarray(value, dtype=np.float64) if isinstance(value, (list, tuple)) else value
        if table.flamelets:
            g = md.create_group("flamelets")
            for key, data in table.flamelets.items():
                g.create_dataset(key, data=data)
        pr = f.create_group("provenance")
        p = table.provenance
        gen = pr.create_group("generator")
        gen.attrs["name"] = p.generator
        gen.attrs["version"] = p.version
        if p.revision is not None:
            gen.attrs["revision"] = p.revision
        pr.attrs["created"] = p.created
        mech = pr.create_group("mechanism")
        mech.attrs["name"] = p.mechanism
        mech.attrs["sha256"] = p.mechanism_sha256
        deps = pr.create_group("dependencies")
        for dep, version in p.dependencies.items():
            deps.attrs[dep] = version
        pr.create_dataset("input", data=p.input, dtype=h5py.string_dtype())


# ------------------------------------------------------------------ reader
def read(path: str | Path) -> Table:
    """A table as written, fields in their stored precision. Does not check it; see check()."""
    with h5py.File(path, "r") as f:
        axes = {}
        for name in _strings(f.attrs["axes"]):
            d = f[f"axes/{name}"]
            a = d.attrs
            params = {k[5:]: float(v) for k, v in a.items() if k.startswith("grid_")}
            axes[name] = Axis(
                d[()],
                str(a["units"]),
                str(a["quantity"]),
                str(a["transform"]),
                str(a["of"]) if "of" in a else None,
                str(a["grid"]) if "grid" in a else None,
                params,
            )
        fields = {
            name: Field(
                d[()], tuple(_strings(d.attrs["axes"])) if len(d.attrs["axes"]) else (), str(d.attrs["units"])
            )
            for name, d in f["fields"].items()
        }
        md = f["model_data"]
        streams = {
            s: Stream(float(g.attrs["T"]), {k: float(v) for k, v in g["Y"].attrs.items()})
            for s, g in md["streams"].items()
        }
        pr = f["provenance"]
        prov = Provenance(
            str(pr["generator"].attrs["name"]),
            str(pr["generator"].attrs["version"]),
            str(pr.attrs["created"]),
            str(pr["mechanism"].attrs["name"]),
            str(pr["mechanism"].attrs["sha256"]),
            {k: str(v) for k, v in pr["dependencies"].attrs.items()},
            pr["input"][()].decode() if isinstance(pr["input"][()], bytes) else str(pr["input"][()]),
            str(pr["generator"].attrs["revision"]) if "revision" in pr["generator"].attrs else None,
        )
        return Table(
            str(f.attrs["model"]),
            str(f.attrs["thermodynamics"]),
            axes,
            fields,
            _strings(f.attrs["species"]) if len(f.attrs["species"]) else [],
            float(f.attrs["pressure"]) if "pressure" in f.attrs else None,
            str(md.attrs["transport"]),
            float(md.attrs["stoichiometric_mixture_fraction"]),
            {k: float(v) for k, v in md["progress_variable"].attrs.items()},
            streams,
            prov,
            {k: str(v) for k, v in md["pdf"].attrs.items()} if "pdf" in md else {},
            {k: d[()] for k, d in md["flamelets"].items()} if "flamelets" in md else {},
            float(md.attrs.get("progress_variable_adjustment", 0.0)),
            {k: _attribute(md.attrs[k]) for k in MODEL_DATA.get(str(f.attrs["model"]), ()) if k in md.attrs},
        )


MODEL_DATA = {"fpi": ("flame", "flammability")}
"""The model's own attributes of /model_data, which read() keeps in Table.model_data."""


def _attribute(value: Any) -> Any:
    if isinstance(value, bytes):
        return value.decode()
    if isinstance(value, np.ndarray):
        return [float(v) for v in value]
    return value.item() if isinstance(value, np.generic) else value


# ------------------------------------------------------------------ check
class _Problems(list[str]):
    def need(self, ok: bool, message: str) -> bool:
        if not ok:
            self.append(message)
        return ok


def _is_number(x: Any) -> bool:
    return isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, (bool, np.bool_))


def _is_string(x: Any) -> bool:
    return isinstance(x, (str, bytes))


def pending(path: str | Path) -> list[str]:
    """The extensions of the format the table uses that Mallard does not run yet: a P axis, which it
    does not read, and H_NORM, which it reads and checks but runs refuse (mallard#1904)."""
    with h5py.File(path, "r") as f:
        names = _strings(f.attrs.get("axes", []))
    out = ["a pressure axis P"] if "P" in names else []
    return out + (["the heat-loss axis H_NORM"] if "H_NORM" in names else [])


def check(path: str | Path) -> list[str]:
    """Every way the table breaks the format (empty when it conforms), independently of Mallard;
    Mallard also refuses runs with the extensions pending() names."""
    p = _Problems()
    try:
        f = h5py.File(path, "r")
    except OSError as e:
        return [f"not an HDF5 file: {e}"]
    with f:
        _check(f, p)
    return list(p)


def _check(f: h5py.File, p: _Problems) -> None:
    a = f.attrs
    if not p.need(a.get("format") == FORMAT, f"root attribute format is not {FORMAT!r}"):
        return
    p.need(_is_number(a.get("version")) and int(a["version"]) == VERSION, "root attribute version is not 1")
    model, thermo = a.get("model"), a.get("thermodynamics")
    if model in RETIRED_MODELS:
        p.append(
            f"model {model!r} is retired: heat-loss tables are fpv with the axis H_NORM; regenerate the table"
        )
    elif model in RESERVED_MODELS:
        p.append(f"model {model!r} is reserved and not supported; supported: {', '.join(MODELS)}")
    elif model not in MODELS:
        p.append(f"model {model!r} is not one of {', '.join(MODELS)}")
    if thermo in RESERVED_THERMODYNAMICS:
        p.append(f"thermodynamics {thermo!r} is reserved and not supported")
    p.need(thermo in THERMODYNAMICS, f"thermodynamics {thermo!r} is not one of {', '.join(THERMODYNAMICS)}")
    if "values" in f and "axes" not in a:
        p.append("layout before the format's revision (one /values dataset): regenerate the table")
        return
    species: list[str] = []
    if p.need("species" in a, "root attribute species is missing"):
        s = np.atleast_1d(a["species"])
        if p.need(s.dtype.kind in "OSU", "root attribute species is not an array of strings"):
            species = _strings(s) if s.size else []
    axis_names: list[str] = []
    if p.need("axes" in a, "root attribute axes is missing"):
        axis_names = _strings(a["axes"])
    p.need(len(axis_names) >= 1, "the table has no axes")
    p.need(len(set(axis_names)) == len(axis_names), "axis names are not unique")
    if "P" not in axis_names:
        p.need(
            _is_number(a.get("pressure")) and float(a["pressure"]) > 0,
            "root attribute pressure is not positive",
        )
    else:
        p.need("pressure" not in a, "root attribute pressure must be absent on a P axis")
    axes = _check_axes(f, axis_names, p)
    weights = _check_model_data(f, p)
    if model == "fpi":
        _check_fpi(f, p)
    _check_provenance(f, p)
    fields = _check_fields(f, axis_names, axes, species, p)
    _check_contract(f, axis_names, axes, fields, species, p)
    if weights is not None and fields is not None:
        _check_progress(f, axes, fields, species, weights, p)


def _check_axes(f: h5py.File, names: list[str], p: _Problems) -> dict[str, NDArray[Any]]:
    axes: dict[str, NDArray[Any]] = {}
    for i, name in enumerate(names):
        where = f"/axes/{name}"
        if not p.need(NAME.match(name) is not None, f"axis name {name!r} is not of the form [A-Z][A-Z0-9_]*"):
            continue
        if not p.need(where in f and isinstance(f[where], h5py.Dataset), f"{where} is missing"):
            continue
        d = f[where]
        nodes = d[()]
        ok = d.dtype == np.float64 and nodes.ndim == 1 and nodes.size >= 2
        ok = ok and bool(np.all(np.isfinite(nodes))) and bool(np.all(np.diff(nodes) > 0))
        if p.need(ok, f"{where}: not float64, 1-D, at least 2 finite strictly increasing nodes"):
            axes[name] = nodes
        for attr in ("units", "quantity", "transform"):
            p.need(_is_string(d.attrs.get(attr)), f"{where}: string attribute {attr} is missing")
        t = d.attrs.get("transform")
        p.need(t in TRANSFORMS, f"{where}: transform {t!r} is not one of {', '.join(TRANSFORMS)}")
        if t == "normalized-variance":
            p.need(
                d.attrs.get("of") in names[:i],
                f"{where}: normalized-variance must name an earlier axis in of",
            )
    lead = names[:1] == ["P"]
    if lead and "P" in axes:
        d = f["axes/P"]
        p.need(d.attrs.get("units") == "Pa", "/axes/P: units must be 'Pa'")
        p.need(d.attrs.get("quantity") == "P", "/axes/P: quantity must be 'P'")
        p.need(d.attrs.get("transform") == "log", "/axes/P: transform must be 'log'")
        p.need(bool(axes["P"][0] > 0), "/axes/P: nodes must be positive")
    rest = names[1:] if lead else names
    p.need("P" not in rest, "a P axis must come first")
    model = f.attrs.get("model")
    layout = FPV_H_AXES if "H_NORM" in rest else FPV_AXES
    if rest == [n for n, *_ in layout]:
        for (name, quantity, transform, of), nodes in zip(layout, (axes.get(n) for n in rest), strict=True):
            d = f[f"axes/{name}"]
            where = f"/axes/{name}"
            p.need(d.attrs.get("units") == "1", f"{where}: units must be '1'")
            p.need(d.attrs.get("quantity") == quantity, f"{where}: quantity must be {quantity!r}")
            p.need(d.attrs.get("transform") == transform, f"{where}: transform must be {transform!r}")
            if of is not None:
                p.need(d.attrs.get("of") == of, f"{where}: of must be {of!r}")
            if nodes is None:
                continue
            p.need(nodes[0] == 0.0, f"{where}: first node must be exactly 0")
            if name == "SZ":
                p.need(0.0 < nodes[-1] <= 1.0, f"{where}: last node must be in (0, 1]")
            else:
                p.need(nodes[-1] == 1.0, f"{where}: last node must be exactly 1")
    elif model in MODELS:
        p.append(
            f"{model} axes must be Z, SZ, LAMBDA, or with heat loss Z, SZ, H_NORM, LAMBDA, in this order, "
            "optionally after P"
        )
    return axes


def _check_model_data(f: h5py.File, p: _Problems) -> dict[str, float] | None:
    if not p.need("model_data" in f, "/model_data is missing"):
        return None
    md = f["model_data"]
    t = md.attrs.get("transport")
    p.need(t in TRANSPORTS, f"/model_data: transport {t!r} is not one of {', '.join(TRANSPORTS)}")
    zst = md.attrs.get("stoichiometric_mixture_fraction")
    p.need(
        _is_number(zst) and 0 < float(zst) < 1, "/model_data: stoichiometric_mixture_fraction not in (0, 1)"
    )
    adjustment = md.attrs.get("progress_variable_adjustment", 0.0)
    p.need(
        _is_number(adjustment) and float(adjustment) >= 0,
        "/model_data: progress_variable_adjustment is not a nonnegative number",
    )
    weights: dict[str, float] | None = None
    if p.need("progress_variable" in md, "/model_data/progress_variable is missing"):
        w = md["progress_variable"].attrs
        if p.need(len(w) > 0, "/model_data/progress_variable has no weights"):
            if p.need(
                all(_is_number(v) for v in w.values()), "/model_data/progress_variable: weights not numbers"
            ):
                weights = {k: float(v) for k, v in w.items()}
    for s in ("fuel", "oxidizer"):
        where = f"/model_data/streams/{s}"
        if not p.need(where in f, f"{where} is missing"):
            continue
        g = f[where]
        T = g.attrs.get("T")
        p.need(_is_number(T) and float(T) > 0, f"{where}: T is not positive")
        if p.need("Y" in g, f"{where}/Y is missing"):
            Y = dict(g["Y"].attrs)
            ok = all(_is_number(v) and 0 <= float(v) <= 1 for v in Y.values())
            if p.need(ok, f"{where}/Y: mass fractions not numbers in [0, 1]"):
                p.need(abs(sum(float(v) for v in Y.values()) - 1) <= 1e-6, f"{where}/Y does not sum to 1")
    return weights


def _check_fpi(f: h5py.File, p: _Problems) -> None:
    md = f.get("model_data")
    if md is None:
        return
    flame = md.attrs.get("flame")
    flame = flame.decode() if isinstance(flame, bytes) else flame
    p.need(flame in FLAMES, f"/model_data: flame {flame!r} is not one of {', '.join(FLAMES)}")
    limits = np.atleast_1d(md.attrs.get("flammability", []))
    ok = limits.shape == (2,) and limits.dtype.kind == "f" and 0.0 < limits[0] < limits[1] < 1.0
    p.need(bool(ok), "/model_data: flammability is not two increasing numbers in (0, 1)")


def _check_provenance(f: h5py.File, p: _Problems) -> None:
    if not p.need("provenance" in f, "/provenance is missing"):
        return
    pr = f["provenance"]
    g = pr.get("generator")
    p.need(
        g is not None and _is_string(g.attrs.get("name")) and _is_string(g.attrs.get("version")),
        "/provenance/generator needs string attributes name and version",
    )
    p.need(_is_string(pr.attrs.get("created")), "/provenance: created is missing")
    p.need("dependencies" in pr, "/provenance/dependencies is missing")
    p.need("input" in pr and isinstance(pr["input"], h5py.Dataset), "/provenance/input is missing")
    m = pr.get("mechanism")
    sha = m.attrs.get("sha256") if m is not None else None
    sha = sha.decode() if isinstance(sha, bytes) else sha
    p.need(
        m is not None
        and _is_string(m.attrs.get("name"))
        and isinstance(sha, str)
        and SHA256.match(sha) is not None,
        "/provenance/mechanism needs name and a sha256 of 64 lowercase hexadecimal digits",
    )


BOUNDS = ("C_MIN", "C_MAX", "H_MIN", "H_MAX")


@dataclass(frozen=True)
class _Read:
    """A field read and found finite: its least and largest values, and the values themselves only
    for the bounds, so the check holds one field of a large table at a time."""

    low: float
    high: float
    values: NDArray[Any] | None = None


def _check_fields(
    f: h5py.File, axis_names: list[str], axes: dict[str, NDArray[Any]], species: list[str], p: _Problems
) -> dict[str, _Read] | None:
    if not p.need("fields" in f, "/fields is missing"):
        return None
    out: dict[str, _Read] = {}
    species_fields = {f"Y_{s}" for s in species} | {f"OMEGA_Y_{s}" for s in species}
    for name, d in f["fields"].items():
        where = f"/fields/{name}"
        p.need(NAME.match(name) is not None or name in species_fields, f"field name {name!r} is not valid")
        if name.startswith("Y_"):
            p.need(name[2:] in species, f"{where}: species {name[2:]!r} is not in the species block")
        read = name in CONTRACT or name in OPTIONAL or name in ENTHALPY_BOUNDS or name in FPI_OPTIONAL
        read = read or name in species_fields and name.startswith("Y_")
        if not read:
            continue
        fa = _strings(d.attrs.get("axes", [])) if len(d.attrs.get("axes", [])) else []
        ok = p.need(d.dtype in (np.float64, np.float32), f"{where}: not float64 or float32")
        ok &= p.need(d.id.get_create_plist().get_nfilters() == 0, f"{where}: has filters")
        ok &= p.need(
            fa == [a for a in axis_names if a in fa], f"{where}: axes {fa} not a subset in table order"
        )
        if ok and all(a in axes for a in fa):
            ok &= p.need(
                d.shape == tuple(len(axes[a]) for a in fa), f"{where}: shape does not match its axes"
            )
        if ok:
            v = d[()]
            if p.need(bool(np.all(np.isfinite(v))), f"{where}: has non-finite values"):
                low, high = (float(v.min()), float(v.max())) if v.size else (np.inf, -np.inf)
                out[name] = _Read(low, high, v if name in BOUNDS else None)
            del v
    return out


def _check_contract(
    f: h5py.File,
    axis_names: list[str],
    axes: dict[str, NDArray[Any]],
    fields: dict[str, _Read] | None,
    species: list[str],
    p: _Problems,
) -> None:
    if fields is None:
        return
    bounds_axes = axis_names[:-1]
    required = dict(CONTRACT)
    required.update({f"Y_{s}": ("1", "all", "[0,1]") for s in species})
    if "H_NORM" in axis_names:
        required.update(ENTHALPY_BOUNDS)
    on_axes = {
        "bounds": bounds_axes,
        "all": axis_names,
        "mixture": axis_names[: axis_names.index("H_NORM")] if "H_NORM" in axis_names else bounds_axes,
    }
    optional = {**OPTIONAL, **(FPI_OPTIONAL if f.attrs.get("model") == "fpi" else {})}
    for name, (units, on, test) in {**required, **optional}.items():
        where = f"/fields/{name}"
        if name not in f["fields"]:
            p.need(name in optional, f"{where} is missing")
            continue
        d = f["fields"][name]
        p.need(d.attrs.get("units") == units, f"{where}: units must be {units!r}")
        want = on_axes[on]
        fa = _strings(d.attrs.get("axes", [])) if len(d.attrs.get("axes", [])) else []
        p.need(fa == want, f"{where}: must live on {want}")
        v = fields.get(name)
        if v is None:
            continue
        tests: dict[str, Callable[[_Read], bool]] = {
            ">0": lambda x: x.low > 0,
            ">1": lambda x: x.low > 1,
            ">=0": lambda x: x.low >= 0,
            "finite": lambda x: True,
            "[0,1]": lambda x: x.low >= 0 and x.high <= 1,
        }
        p.need(tests[test](v), f"{where}: values fail {test}")
    for low, high in (("C_MIN", "C_MAX"), ("H_MIN", "H_MAX")):
        lo, hi = fields.get(low), fields.get(high)
        if lo is None or hi is None or lo.values is None or hi.values is None:
            continue
        if lo.values.shape == hi.values.shape:
            p.need(bool(np.all(hi.values >= lo.values)), f"{high} < {low} at some node")


def _check_progress(
    f: h5py.File,
    axes: dict[str, NDArray[Any]],
    fields: dict[str, _Read],
    species: list[str],
    weights: dict[str, float],
    p: _Problems,
) -> None:
    missing = [s for s in weights if s not in species]
    if not p.need(not missing, f"progress variable species {missing} are not in the species block"):
        return
    names = ["C_MIN", "C_MAX", *(f"Y_{s}" for s in weights)]
    if not all(n in fields for n in names) or "LAMBDA" not in axes:
        return
    lo_read, hi_read = fields["C_MIN"].values, fields["C_MAX"].values
    assert lo_read is not None and hi_read is not None
    lo, hi = lo_read.astype(float), hi_read.astype(float)
    lam = axes["LAMBDA"]
    Y = [(w, f["fields"][f"Y_{s}"]) for s, w in weights.items()]
    if lo.ndim == 0 or any(d.shape != (*lo.shape, len(lam)) for _, d in Y):
        return
    err = 0.0
    for i in range(lo.shape[0]):
        C_bounds = lo[i][..., None] + lam * (hi[i] - lo[i])[..., None]
        C_species = sum(w * d[i].astype(float) for w, d in Y)
        err = max(err, float(np.max(np.abs(C_species - C_bounds))))
    f32 = any(f["fields"][n].dtype == np.float32 for n in names)
    adjustment = f["model_data"].attrs.get("progress_variable_adjustment", 0.0)
    tol = (1e-6 if f32 else 1e-9) + (float(adjustment) if _is_number(adjustment) else 0.0)
    p.need(err <= tol, f"C_MIN + LAMBDA (C_MAX - C_MIN) differs from sum_k w_k Y_k by {err:.3g} > {tol:g}")
