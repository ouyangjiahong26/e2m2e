"""值域表与模型值域一致的门禁（#918）。

`valid_ranges` 删除后，调用方从概念与约定页的请求值域一节读设计、族生成与
拟 DRO 请求的取值区间和离散选项。本文件从模型侧取值域，要求文档表格逐行
一致，区间、单位、排除值或离散选项漂移时测试失败。拟 DRO 的分支网格规则写在
文字里，本文件把它与模型里的网格常量比对，字段单位与字段说明逐项比对。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, get_args

import pytest
from pydantic import ValidationError

import e2m2e.orbit.models.design as design_module
from e2m2e.data.templates.design import RO_RESONANCE_DIRECTIONS
from e2m2e.orbit.models.design import (
    _DIRECTION_VALUES,
    _ORBIT_TYPE_RANGES,
    ResolvedOrbitDesignRequest,
)
from e2m2e.orbit.models.family import (
    _FAMILY_LIBRATION_POINT_RANGES,
    ResolvedOrbitFamilySpec,
)
from e2m2e.orbit.models.quasi_dro import (
    _GRID_MIN,
    BuiltinDroSeed,
    QuasiDroContinuationRequest,
    QuasiDroDesignRequest,
    QuasiDroSeedSource,
)
from e2m2e.orbit.models.ranges import NumericRange

pytestmark = pytest.mark.aux

_DOC = Path(__file__).resolve().parents[2] / "docs" / "guide" / "concepts.md"
_SECTION = "## 请求值域"

# 按平动点展开的设计上下文，与请求模型的条件分支一一对应。
_DESIGN_POINT_CONTEXTS = (
    ("halo", 1),
    ("halo", 2),
    ("lissajous", 1),
    ("lissajous", 2),
    ("lissajous", 3),
    ("lyapunov", 3),
)

_DESIGN_HEADING = "### 单轨设计的条件值域"
_DESIGN_OPTIONS_HEADING = "### 单轨设计的离散选项"
_FAMILY_HEADING = "### 族生成的条件值域"
_FAMILY_OPTIONS_HEADING = "### 族生成的离散选项"
_QUASI_DESIGN_HEADING = "### 拟 DRO 单条设计的字段区间"
_QUASI_CONTINUATION_HEADING = "### 拟 DRO 分支延拓的字段区间"
_QUASI_SEED_HEADING = "### 内置 DRO 种子的字段区间"
_QUASI_OPTIONS_HEADING = "### 拟 DRO 的离散选项"

_RANGE_HEADER = ["上下文", "字段", "区间", "单位", "排除值"]
_DESIGN_OPTION_HEADER = ["上下文", "字段", "合法值"]
_FAMILY_OPTION_HEADER = ["族", "字段", "合法值"]
_FIELD_RANGE_HEADER = ["字段", "区间", "单位"]
_FIELD_OPTION_HEADER = ["字段", "合法值"]

# 单轨设计的离散选项：字段、构造请求的最小载荷，以及确认越界被拒的取值。
_DESIGN_OPTION_PROBES = (
    ("low_lunar_orbit", "direction", {"orbit_type": "low_lunar_orbit"}),
    (
        "resonant_orbit",
        "resonance_direction",
        {"orbit_type": "resonant_orbit", "resonance_p": 2, "resonance_q": 1},
    ),
)
_INVALID_OPTION = "sideways"

# 拟 DRO 字段单位：单位写在字段说明里，模型不再单独给出单位表。
_QUASI_UNIT_TOKENS = (
    (QuasiDroDesignRequest, "strobe_period", "TU"),
    (QuasiDroDesignRequest, "phase_xy", "rad"),
    (QuasiDroDesignRequest, "phase_z", "rad"),
    (QuasiDroDesignRequest, "w_xy", "月球距离单位"),
    (QuasiDroDesignRequest, "w_z", "月球距离单位"),
    (QuasiDroContinuationRequest, "strobe_period", "TU"),
    (QuasiDroContinuationRequest, "initial_step", "月球距离单位"),
    (QuasiDroContinuationRequest, "min_step", "月球距离单位"),
    (QuasiDroContinuationRequest, "max_step", "月球距离单位"),
    (BuiltinDroSeed, "amplitude_km", "km"),
)

_QUASI_UNITS = {(model, field): token for model, field, token in _QUASI_UNIT_TOKENS}

# 没有区间约束、不进表格的字段，单位只写在文字里。
_QUASI_PROSE_UNITS = (
    (QuasiDroDesignRequest, "phase_xy", "rad"),
    (QuasiDroDesignRequest, "phase_z", "rad"),
)

_CANDIDATE_POINTS: tuple[int | None, ...] = (None, 1, 2, 3, 4, 5)


def _context_key(name: str, point: int | None) -> str:
    return name if point is None else f"{name}_L{point}"


def _render(numeric_range: NumericRange) -> str:
    """区间写法：有界时与校验报错的 `format_interval` 一致，无界侧写明。"""
    left = "(" if numeric_range.minimum is None or not numeric_range.minimum_inclusive else "["
    right = ")" if numeric_range.maximum is None or not numeric_range.maximum_inclusive else "]"
    low = "无下界" if numeric_range.minimum is None else numeric_range.minimum
    high = "无上界" if numeric_range.maximum is None else numeric_range.maximum
    return f"{left}{low}, {high}{right}"


def _render_excluded(numeric_range: NumericRange) -> str:
    return ", ".join(str(value) for value in numeric_range.excluded_values)


def _range_rows(
    contexts: list[tuple[str, int | None]],
    fetch: Any,
    units: Any,
) -> dict[tuple[str, str], tuple[str, ...]]:
    rows: dict[tuple[str, str], tuple[str, ...]] = {}
    for name, point in contexts:
        for field, numeric_range in fetch(name, point).items():
            rows[(_context_key(name, point), field)] = (
                _render(numeric_range),
                units.get(field, ""),
                _render_excluded(numeric_range),
            )
    return rows


def _design_contexts() -> list[tuple[str, int | None]]:
    return [*((name, None) for name in _ORBIT_TYPE_RANGES), *_DESIGN_POINT_CONTEXTS]


def _family_contexts() -> list[tuple[str, int | None]]:
    contexts: list[tuple[str, int | None]] = []
    for family, points in _FAMILY_LIBRATION_POINT_RANGES.items():
        if points:
            contexts.extend((family, point) for point in points)
        else:
            contexts.append((family, None))
    return contexts


def _expected_design_rows() -> dict[tuple[str, str], tuple[str, ...]]:
    return _range_rows(
        _design_contexts(),
        lambda name, point: ResolvedOrbitDesignRequest.valid_ranges(name, collinear_point=point),
        ResolvedOrbitDesignRequest.field_units(),
    )


def _expected_family_rows() -> dict[tuple[str, str], tuple[str, ...]]:
    return _range_rows(
        _family_contexts(),
        lambda name, point: ResolvedOrbitFamilySpec.valid_ranges(name, libration_point=point),
        ResolvedOrbitFamilySpec.field_units(),
    )


def _expected_family_option_rows() -> dict[tuple[str, str], tuple[str, ...]]:
    rows: dict[tuple[str, str], tuple[str, ...]] = {}
    for family in _FAMILY_LIBRATION_POINT_RANGES:
        for field, values in ResolvedOrbitFamilySpec.valid_options(family).items():
            rows[(family, field)] = ("、".join(values),)
    return rows


def _numeric_range(metadata: list[Any]) -> NumericRange | None:
    """由字段约束元数据还原区间，取不到约束时返回 None。"""
    minimum: float | None = None
    maximum: float | None = None
    lower_open = False
    upper_open = False
    seen = False
    for item in metadata:
        if hasattr(item, "gt"):
            minimum, lower_open, seen = item.gt, True, True
        elif hasattr(item, "ge"):
            minimum, seen = item.ge, True
        elif hasattr(item, "lt"):
            maximum, upper_open, seen = item.lt, True, True
        elif hasattr(item, "le"):
            maximum, seen = item.le, True
    if not seen:
        return None
    return NumericRange(
        minimum,
        maximum,
        minimum_inclusive=not lower_open,
        maximum_inclusive=not upper_open,
    )


def _expected_field_rows(model: type[Any]) -> dict[str, tuple[str, ...]]:
    rows: dict[str, tuple[str, ...]] = {}
    for name, info in model.model_fields.items():
        numeric_range = _numeric_range(list(info.metadata))
        if numeric_range is not None:
            rows[name] = (_render(numeric_range), _QUASI_UNITS.get((model, name), ""))
    return rows


def _expected_design_option_rows() -> dict[tuple[str, str], tuple[str, ...]]:
    return {
        ("low_lunar_orbit", "direction"): ("、".join(_DIRECTION_VALUES),),
        ("resonant_orbit", "resonance_direction"): ("、".join(RO_RESONANCE_DIRECTIONS),),
    }


def _expected_seed_sources() -> tuple[str, ...]:
    union = get_args(QuasiDroSeedSource)[0]
    return tuple(
        get_args(member.model_fields["source"].annotation)[0] for member in get_args(union)
    )


def _shape_orbit_types() -> tuple[str, ...]:
    """形状模型声明的全部轨道类型。"""
    names: set[str] = set()
    for name in design_module.__all__:
        if not name.endswith("OrbitShape"):
            continue
        fields = getattr(getattr(design_module, name), "model_fields", None)
        if fields is None or "orbit_type" not in fields:
            continue
        names.update(get_args(fields["orbit_type"].annotation))
    return tuple(sorted(names))


def _range_signature(ranges: dict[str, NumericRange]) -> frozenset[tuple[Any, ...]]:
    return frozenset(
        (
            field,
            numeric_range.minimum,
            numeric_range.maximum,
            numeric_range.minimum_inclusive,
            numeric_range.maximum_inclusive,
            numeric_range.excluded_values,
        )
        for field, numeric_range in ranges.items()
    )


def _section_lines() -> list[str]:
    lines = _DOC.read_text(encoding="utf-8").splitlines()
    start = next(
        (index for index, line in enumerate(lines) if line.strip() == _SECTION),
        None,
    )
    assert start is not None, f"{_DOC.name} 缺少 {_SECTION} 一节"
    for index in range(start + 1, len(lines)):
        if lines[index].startswith("## "):
            return lines[start:index]
    return lines[start:]


def _cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def _documented_table(heading: str, header: list[str], key_size: int) -> dict[Any, tuple[str, ...]]:
    lines = _section_lines()
    start = next((index for index, line in enumerate(lines) if line.strip() == heading), None)
    assert start is not None, f"请求值域一节缺少小节 {heading}"
    table: list[list[str]] = []
    for line in lines[start + 1 :]:
        stripped = line.strip()
        if stripped.startswith("|"):
            table.append(_cells(stripped))
        elif table:
            break
    assert table, f"{heading} 下没有表格"
    assert table[0] == header, f"{heading} 的表头应为 {header}，实际 {table[0]}"
    documented: dict[Any, tuple[str, ...]] = {}
    for row in table[2:]:
        key = row[0] if key_size == 1 else tuple(row[:key_size])
        assert key not in documented, f"{heading} 重复行 {key}"
        documented[key] = tuple(row[key_size:])
    return documented


def test_design_range_table_matches_the_models() -> None:
    """单轨设计的条件值域表与请求模型逐行一致。"""
    documented = _documented_table(_DESIGN_HEADING, _RANGE_HEADER, key_size=2)
    assert documented == _expected_design_rows()


def test_design_contexts_cover_every_accepted_point() -> None:
    """模型接受的每个上下文都有对应的文档行，新增上下文时失败。"""
    covered = {
        _range_signature(ResolvedOrbitDesignRequest.valid_ranges(name, collinear_point=point))
        for name, point in _design_contexts()
    }
    missing = []
    for orbit_type in _shape_orbit_types():
        for point in _CANDIDATE_POINTS:
            try:
                ranges = ResolvedOrbitDesignRequest.valid_ranges(orbit_type, collinear_point=point)
            except ValueError:
                continue
            if _range_signature(ranges) not in covered:
                missing.append(_context_key(orbit_type, point))
    assert not missing, f"模型接受但文档未覆盖的上下文：{missing}"


def test_design_option_table_matches_the_models() -> None:
    """单轨设计的离散选项表与请求模型的接受与拒绝行为一致。"""
    documented = _documented_table(_DESIGN_OPTIONS_HEADING, _DESIGN_OPTION_HEADER, key_size=2)
    assert documented == _expected_design_option_rows()
    for context, field, payload in _DESIGN_OPTION_PROBES:
        for value in documented[(context, field)][0].split("、"):
            ResolvedOrbitDesignRequest.model_validate({**payload, field: value})
        with pytest.raises(ValidationError):
            ResolvedOrbitDesignRequest.model_validate({**payload, field: _INVALID_OPTION})


def test_family_range_table_matches_the_models() -> None:
    """族生成的条件值域表与请求模型逐行一致。"""
    documented = _documented_table(_FAMILY_HEADING, _RANGE_HEADER, key_size=2)
    assert documented == _expected_family_rows()


def test_family_option_table_matches_the_models() -> None:
    """族生成的离散选项表与请求模型逐行一致。"""
    documented = _documented_table(_FAMILY_OPTIONS_HEADING, _FAMILY_OPTION_HEADER, key_size=2)
    assert documented == _expected_family_option_rows()


def test_quasi_dro_design_field_table_matches_the_models() -> None:
    """拟 DRO 单条设计的字段区间表与字段约束一致。"""
    documented = _documented_table(_QUASI_DESIGN_HEADING, _FIELD_RANGE_HEADER, key_size=1)
    assert documented == _expected_field_rows(QuasiDroDesignRequest)


def test_quasi_dro_continuation_field_table_matches_the_models() -> None:
    """拟 DRO 分支延拓的字段区间表与字段约束一致。"""
    documented = _documented_table(_QUASI_CONTINUATION_HEADING, _FIELD_RANGE_HEADER, key_size=1)
    assert documented == _expected_field_rows(QuasiDroContinuationRequest)


def test_builtin_dro_seed_field_table_matches_the_models() -> None:
    """内置 DRO 种子的字段区间表与字段约束一致。"""
    documented = _documented_table(_QUASI_SEED_HEADING, _FIELD_RANGE_HEADER, key_size=1)
    assert documented == _expected_field_rows(BuiltinDroSeed)


def test_quasi_dro_seed_source_options_match_the_models() -> None:
    """拟 DRO 种子来源的合法值与种子联合类型一致。"""
    documented = _documented_table(_QUASI_OPTIONS_HEADING, _FIELD_OPTION_HEADER, key_size=1)
    assert documented == {"seed.source": ("、".join(_expected_seed_sources()),)}


def test_quasi_dro_rules_match_the_models() -> None:
    """拟 DRO 的网格规则与字段单位与模型一致。"""
    section = "\n".join(_section_lines())
    assert f"不小于 {_GRID_MIN} 的奇数" in section
    for model, field, token in _QUASI_UNIT_TOKENS:
        description = model.model_fields[field].description or ""
        assert token in description, f"{model.__name__}.{field} 的说明里没有单位 {token}"
    for model, field, token in _QUASI_PROSE_UNITS:
        description = model.model_fields[field].description or ""
        assert token in description, f"{model.__name__}.{field} 的说明里没有单位 {token}"
        line = next((item for item in _section_lines() if f"`{field}`" in item), None)
        assert line is not None, f"请求值域一节没有写 {field}"
        assert token in line, f"请求值域一节里 {field} 的单位不是 {token}"
