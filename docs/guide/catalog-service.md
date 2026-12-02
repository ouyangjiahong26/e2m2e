# 轨道数据服务

轨道数据服务把仓库的基线轨道数据集以只读 HTTP 接口和整包下载提供出来，地址是 <https://data.cislunarspace.cn>。服务匿名可读，只允许 GET 与 HEAD，不提供写入。

数据集按版本发布。每次构建从仓库基线数据集展开，版本号取基线版本加来源提交的前 12 位，例如 `5.9.13+b2a6eb4cb74d`。源目录有未提交改动时，版本号再附加 `-src` 与内容摘要前 8 位，避免同版本复用旧数据。清单、健康检查与每条查询的 `meta` 都带版本号，响应头 `X-Dataset-Version` 也带。

## 先看清单

```bash
curl https://data.cislunarspace.cn/v1/manifest
```

清单字段：

- `dataset_version`：数据集版本。
- `baseline_version`：基线数据集版本。
- `package_version`：构建所用包版本。
- `source.repository`、`source.commit`：来源仓库与提交。
- `source.dirty`、`source.content_sha256`：源目录是否有未提交改动，以及源文件内容摘要。
- `built_at`：构建时间，UTC。
- `record_count`、`family_count`：记录数与轨道族数。
- `archives`：两个归档包的字节数与 SHA-256。

健康检查：

```bash
curl https://data.cislunarspace.cn/healthz
```

## 查询记录

```bash
curl 'https://data.cislunarspace.cn/v1/records?orbit_family=dro&limit=5'
```

支持的查询参数：

| 参数 | 含义 |
|---|---|
| `orbit_family` | 轨道族，如 `dro`、`halo`、`lissajous` |
| `family_id` | 生成批次标识，如 `baseline-dro` |
| `libration_point` | 平动点编号，1 到 5 |
| `orbit_class` | 实测轨道类别，CR3BP 周期族通常为空 |
| `taxonomy_label` | 分类标签，命中任一即匹配 |
| `tag` | 记录标签，可重复或逗号分隔 |
| `status` | 收敛状态，如 `converged` |
| `has_cr3bp` | 是否有 CR3BP 段，`true` 或 `false` |
| `has_ephemeris` | 是否有星历段，`true` 或 `false` |
| `jacobi_min`、`jacobi_max` | Jacobi 常数区间，与记录区间相交即匹配 |
| `amplitude_min_km`、`amplitude_max_km` | 主振幅区间，单位 km |
| `limit` | 每页条数，1 到 500，默认 50 |
| `offset` | 跳过条数，默认 0 |

参数之间是逻辑与。未知参数返回 400。返回的 `meta` 里有 `total`、`limit`、`offset` 与 `dataset_version`。

## 取单条记录与数组段

```bash
curl https://data.cislunarspace.cn/v1/records/baseline-dro-m0000
curl -o baseline-dro-m0000.npz \
  https://data.cislunarspace.cn/v1/records/baseline-dro-m0000/arrays
```

元数据接口返回记录 JSON，`meta.arrays_url` 指向数组段的 NPZ。数组段文件可直接用 numpy 读取：

```python
import numpy as np

with np.load("baseline-dro-m0000.npz") as arrays:
    print(arrays.files)
    print(arrays["cr3bp/states"].shape)
```

记录不存在或编号不合法返回 404，错误码为 `RECORD_NOT_FOUND`。记录没有数组段文件时返回 404，错误码为 `ARRAYS_NOT_FOUND`。

## 下载整包

| 地址 | 内容 |
|---|---|
| `/v1/baseline/archive` | v1 基线束包，含 JSON 与 NPZ，供 `import_baseline` 导入 |
| `/v1/catalog/archive` | v2 目录记录包，解压后可直接作为库目录打开 |

v2 目录包的使用：

```python
import zipfile

from e2m2e.api import Facade
from e2m2e.api.config import Config

zipfile.ZipFile("catalog.zip").extractall("catalog")
facade = Facade(Config(catalog_dir="catalog"))
record = facade.catalog.catalog_get(record_id="baseline-dro-m0000")
print(record.orbit_family, record.record_id)
```

v1 基线包的导入：

```python
import zipfile
from pathlib import Path

from e2m2e.data.catalog import CatalogStore, import_baseline

zipfile.ZipFile("baseline.zip").extractall("baseline")
store = CatalogStore("my-catalog")
print(import_baseline(store, Path("baseline")))
```

基线包与目录包的布局、记录格式与导入语义见[轨道库](/guide/catalog.html)。

## 错误与只读约束

响应统一使用 `{status, data, error, meta}` 信封。错误码：

| 错误码 | HTTP 状态 | 含义 |
|---|---|---|
| `INVALID_PARAMS` | 400 | 查询参数未知、类型不符或超出范围 |
| `RECORD_NOT_FOUND` | 404 | 记录不存在或编号不合法 |
| `ARRAYS_NOT_FOUND` | 404 | 记录没有数组段文件 |
| `ARCHIVE_NOT_FOUND` | 404 | 归档包缺失 |
| `NOT_FOUND` | 404 | 路径不存在 |
| `METHOD_NOT_ALLOWED` | 405 | 使用了 GET 或 HEAD 之外的方法 |
| `SERVICE_BUSY` | 503 | 同时下载数已达上限，响应带 `Retry-After` |

服务没有写入、删除或上传接口。nginx 与应用两层都拒绝写方法。

## 范围

服务只提供现有周期轨道记录与基线束。拟周期环面星历记录不在范围内，边界见 `.out-of-scope/invariant-torus-qpit.md`。
