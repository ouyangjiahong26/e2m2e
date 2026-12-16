# 轨道库

轨道库把设计结果逐条保存为记录，一条轨道对应一条记录。记录是事实来源，`catalog.db` 是可重建的索引。库必须先打开，生成、入库、查询、标注、导出与批量扫描都以开库为前提。

## 开库

库默认关闭。必须显式给目录，否则任何库操作报 `CATALOG_NOT_CONFIGURED`：

```python
import tempfile
from pathlib import Path

from e2m2e.api import Catalog, DesignOrbitRequest, design_orbit
from e2m2e.api.config import Config

catalog_dir = Path(tempfile.mkdtemp(prefix="e2m2e-catalog-"))
config = Config(catalog_dir=str(catalog_dir), catalog_enabled=True)
catalog = Catalog(config)
```

- `catalog_dir`：库目录。也可以用 `E2M2E_CATALOG_DIR` 环境变量。
- `catalog_enabled=True`：任务结果自动入库，缺省关闭。关着时设计照常返回，只是没有 `record_id`。

## 生成一族并入库

```python
family = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_family",
            "family": {
                "orbit_type": "dro",
                "min_amplitude_km": 2000.0,
                "max_amplitude_km": 8000.0,
            },
            "n_orbits": 3,
            "window": {"duration": 86400.0, "output_step": 3600.0},
        }
    ),
    config=config,
    catalog=catalog,
)
print(family.status.name, family.generated_members, family.family_id)
```

族延拓逐成员执行星历修正并入库，返回批次标识 `family_id`。`generated_members` 是生成的 CR3BP 成员数，`succeeded_members` 与 `failed_members` 分别是星历修正成功与失败的成员数，`stop_reason` 说明延拓停止原因。成功成员的记录同时保存 `cr3bp/` 与 `eph/` 数组段，一轨一记录。族字段与取值见[轨道设计](/guide/orbit-design.html)与[参考层](/reference/api/e2m2e/api/models/family.html)。

## 查询与取回

```python
summary = catalog.catalog_query(orbit_family="dro")
print(len(summary.records))
record = catalog.catalog_get(record_id=summary.records[0].record_id)
print(sorted(k for k in record.arrays if k.startswith("cr3bp/")))
```

- `catalog_query` 全字段可选、逻辑与，返回摘要列表，不含数组段与请求快照。
- `catalog_get` 取完整记录。`arrays` 里 `cr3bp/` 前缀是 CR3BP 参考轨道，`eph/` 前缀是星历修正后的任务轨道。
- 记录对象有 `to_ephemeris_table()` 与 `to_orbit()` 两个便捷方法。

## 标注与导出

```python
tagged = catalog.catalog_tag(record_id=record.record_id, tags=["tutorial"])
print(tagged.record.tags)

exported = catalog.catalog_export(
    orbit_family="dro", dest=str(catalog_dir / "dro.zip")
)
print(exported.exported_count, exported.dest)
```

`catalog_tag` 的标签整体替换，`note` 传 `None` 表示保留原值。`catalog_export` 把查询子集打包成 zip，包内带标注，可直接作为库打开。

## 批量扫描

```python
sweep = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_sweep",
            "orbit_types": ["halo"],
            "libration_points": [2],
            "max_amplitudes_km": [3000.0],
            "n_orbits": 1,
        }
    ),
    config=config,
    catalog=catalog,
)
print(sweep.succeeded, sweep.failed)
```

`orbit_sweep` 任务在参数空间上批量生成并入库。网格是族、平动点与主参数维度的组合，主参数维度在振幅或近月点高度、能量窗口与 lissajous 二维振幅之间三选一。全部十五个族也可以用 `family_requests` 逐项给出完整族参数。部分点失败时已生成的记录保留，`succeeded` 与 `failed` 计数，失败点的状态与 `message` 在 `points` 里。

## 术语清单

```python
terminology = catalog.catalog_terminology()
print(len(terminology.taxonomy_labels), len(terminology.orbit_families))
```

返回分类标签、轨道族与转移类型的闭值集，即这些字段允许取值的封闭集合。包版本即术语版本，升级后重新取一次。

## 删除

```python
deleted = catalog.catalog_delete(record_id=record.record_id)
print(deleted.deleted)
```

删除不可撤销。删除前先 `catalog_export` 备份。

## 库的目录结构

- `records/*.json` 与 `*.npz`：事实来源。
- `catalog.db`：派生索引，可重建。
- 目录配置与自动入库都由调用方显式开启，不会隐式建库。

## 失败处理

- `CATALOG_NOT_CONFIGURED`：没配目录。
- `RECORD_NOT_FOUND`：id 拼错或记录被删，先 `catalog_query` 查。
- `INVALID_PARAMS`：族与字段组合不支持，`message` 给允许的取值。
- 扫描失败不中断整批，逐点结局可查。

需要直接使用公共基线数据时，见[轨道数据服务](/guide/catalog-service.html)，它提供只读查询接口与整包下载。

