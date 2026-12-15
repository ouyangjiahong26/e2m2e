# 重力场数据文件

本目录随包提供地球与月球的球谐重力场系数及月球固体潮 Love 数。
`GravityField` 经 `load_gravity_file` 按扩展名读取 `.gfc` 与 `.cof` 文件，
月球固体潮 Love 数由 `e2m2e.algorithm.forces.earth_tide.load_love_number_file`
读取。默认文件映射在 `e2m2e/algorithm/forces/gravity_field.py`。

## 文件一览

| 文件 | 用途 | 格式与规模 |
| --- | --- | --- |
| `egm96_to10.gfc` | 地球默认重力场，`GravityField("EARTH")` | ICGEM `.gfc`，头部声明 `max_degree 10`，当前只给出 degree 0 与 degree 2 系数 |
| `EGM96.cof` | 高保真地球重力场，研究脚本、诊断脚本与 GMAT 对比使用 | GMAT `.cof`，360x360 系数，约 3.9 MB |
| `grgm900c.cof` | 月球默认重力场，`GravityField("MOON")` | GMAT `.cof`，由 900x900 截断到 360x360，约 3.9 MB |
| `grgm900c.tide` | 月球固体潮 Love 数，`GravityField("MOON", tide_mode="solid")` 使用 | GMAT Love 数文本，3 行系数 |

## 各文件说明

### `egm96_to10.gfc`

地球 EGM96 模型的截断文件，模型名 `EGM96_to10`，来源为 NASA GSFC 的 EGM96
（Lemoine et al., 1998）。头部参数为 `earth_gravity_constant 398600.4415` km^3/s^2、
`radius 6378.1363` km、`max_degree 10`、`norm fully_normalized`。当前入库文件只包含
degree 0 与 degree 2 的系数，其余 degree 的系数按零处理，用于 J2 传播验证。

重新生成需要完整的 EGM96 `.gfc` 文件。脚本按 `max_degree` 保留所有 degree 不超过
10 的 `gfc` 行并改写头部，因此从完整文件生成的结果会包含 degree 3 至 10 的系数，
比当前入库的最小文件更完整：

```bash
python scripts/prepare_egm96_to10.py \
  --input /path/to/EGM96.gfc \
  --output e2m2e/algorithm/forces/data/egm96_to10.gfc \
  --max-degree 10
```

### `EGM96.cof`

完整的地球 EGM96 360x360 球谐系数，按 GMAT `.cof` 格式存放。文件头标注来源为
`egm96_to360.ascii : [360x360] EGM96 using epoch of 1986`，注释头之后的第一条
数据记录行为 `POTFIELD360360`。地球默认重力场不使用该文件。
`scripts/diagnose_quasi_dro_high_fidelity.py`、
`scripts/diagnose_quasi_dro_perturbations.py`、
`scripts/research/force_difference_budget.py` 与
`scripts/research/high_fidelity_reference.py` 显式传入该文件，
`scripts/generate_gmat_leo_script.py` 生成的 GMAT 脚本引用该文件名，
`tests/tools/test_force_difference_budget.py` 核对加速度上下文使用的重力文件名。

该文件由 NASA GSFC 的 `egm96_to360.ascii` 系数转换为 GMAT COF 格式，转换脚本不在
本仓库内。需要更新时从 NASA GSFC 取得完整系数文件，按同一 COF 头部格式转换并重跑
重力与高保真传播相关测试。

### `grgm900c.cof`

月球 GRAIL GSFC 重力模型 GRGM900C，原始阶次为 900x900，本文件按头部说明截断到
360x360。文件头标注来源为 `gggrx_0900c_sha.tab`，注释头之后的第一条数据记录
行为 `POTFIELD360360`。
该文件是 `GravityField("MOON")` 的默认重力场，用于月球附近的传播、设计与固体潮
修正。

截断与格式转换不在本仓库的脚本内完成。需要更新时从 NASA GSFC 取得 `gggrx_0900c_sha.tab`
并按同一头部与 COF 格式生成，保持系数为完全正规化，并重跑月球重力与固体潮测试。

### `grgm900c.tide`

月球固体潮 Love 数文件，文件头标注为 GMAT 的 `grgm900c.cof` 固体潮模型。每行格式为
`k n m value`，以 `%` 或 `#` 开头的行与空行被忽略。文件给出 degree 2、order 0、1、2
三项，Love 数均为 `0.024116`，对应月球只有 k_2 项。地球固体潮的 Love 数以常量形式
写在 `e2m2e/algorithm/forces/earth_tide.py`，不经过该文件。

该文件只有三行系数，可直接按上述格式编辑或用同格式重建。修改后需重跑
`tests/numerical/forces/physics/test_earth_tide.py` 与 `grgm900c.cof` 的固体潮算例。
