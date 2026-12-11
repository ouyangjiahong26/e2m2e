# DRO 星历模型共享包

本包是 ``scripts/research/`` 下 DRO 星历模型各脚本共用的定义层（#1003）。频率提取、
格点识别、结果数据类与 manifest 只在这里定义一次，各研究脚本导入使用。包只被
``scripts/`` 下的研究入口与 ``tests/tools/`` 的回归测试使用，不进 ``e2m2e`` 包，不提供
公开 API、MCP、CLI 或 catalog 入口。

## 模块

| 模块 | 内容 |
| --- | --- |
| ``naff`` | Hann^p 窗的 NAFF 频率提取：``NaffResult`` 与 ``naff``，以及等间距网格校验 ``uniform_step`` |
| ``lattice`` | 受迫格点分类：``LatticeResult``、``lattice`` 与 ``LATTICE_TOL`` 等默认值 |
| ``products`` | 结果数据类与 npz 字段映射：``ReferenceOrbit``、``LongTermB``、``Torus``、``SixParameter`` 及其配套类型 |
| ``manifest`` | 统一 manifest：schema 编号、旧编号表、校验和、读写与版本核对 |
| ``errors`` | 结果文件读取的错误类型：``SchemaVersionError``、``ChecksumMismatchError``、``ProductFileError`` |

``NaffResult`` 的字段是角频率、复系数、幅度、常数项、窗口中心与长度、瑞利分辨率、
两个残差与 Gram 条件数。``LatticeResult`` 的字段是格点基频、各谱线是否落在格点上、误差、
最近的 m 与 k、阶数与容差。两者由 ``ephem_dro_reference.py``、``ephem_dro_torus.py``
与 ``floquet_start.py`` 的分析段使用。

## 数据类

四类结果文件各有一个数据类，字段显式声明，npz 映射由 ``arrays()`` 与 ``from_arrays()`` 给出。

| 数据类 | 结果文件 | 说明 |
| --- | --- | --- |
| ``ReferenceOrbit`` | ``reference_orbit.npz`` | 节点状态、0.5 天采样、旋转系与段内 STM、连续性缺陷，附牛顿迭代与分块延拓记录 |
| ``LongTermB`` | ``long_term_b.npz`` | 节点与采样的 B、常数标准形 D、选取参数、诊断量与选取窗口 |
| ``Torus`` | ``torus.npz`` | 各窗口的面内与面外拟周期拟合，按 ``w<i>_`` 前缀存字段 |
| ``SixParameter`` | ``six_parameter.npz`` | 物理换算系数 ``PhysicalScales`` 与各模式示例，按 ``e<i>_`` 前缀存字段 |

配套类型 ``ReferenceOrbitPreset``、``NewtonIteration``、``BlockExtension``、
``ExtensionHistory``、``GuessSettings``、``QpfitResult``、``TorusWindow``、
``PhysicalScales``、``CharacterizationParameters`` 与 ``ExampleResult`` 同样在
``products`` 里定义。

``from_arrays`` 兼容 #1003 之前的结果文件：参考轨道缺 ``x0`` 与 ``anchor_index`` 时取预设值
与节点网格推导值，收敛判据与收敛标记由调用方按 manifest 的 ``convergence`` 节传入，
不补默认值。长期准 Floquet 变换 B(t) 缺 ``select_window`` 时由调用方按节点跨度补齐。

## manifest

manifest 的外壳字段固定为 ``schema``、``tool``、``created_utc`` 与 ``files``，工具自己的
节放在它们之间。``files`` 的每项记 ``name``、``bytes`` 与 ``sha256``，读取时逐项核对。

- 新结果文件统一写 ``schema = e2m2e.dro_model/1``，``tool`` 记生成工具，例如 ``long_term_b``。
- 旧结果文件按 ``manifest.LEGACY_SCHEMAS`` 里各工具登记的编号读取，例如
  ``e2m2e.long_term_b/1`` 与 ``e2m2e.ephem_dro_reference/3``。编号不在表里时抛
  ``SchemaVersionError`` 并列出接受的编号。
- 统一 schema 的 manifest 按 ``tool`` 核对生成工具，用别的工具读取同样抛
  ``SchemaVersionError``。
- 结果文件缺失或校验和不符时抛 ``ChecksumMismatchError``。三类错误都继承
  ``ValueError``，调用方原有的 ``except ValueError`` 仍可捕获。

``write_manifest`` 负责外壳字段与校验和，``read_manifest`` 负责版本与校验和核对，
``file_entry``、``input_entry``、``write_sums`` 提供逐文件记录与 ``SHA256SUMS`` 清单。
结果文件在子目录时给 ``write_manifest`` 传 ``root``，``files`` 里记相对根目录的路径，同名
文件不会互相覆盖。
工具节不得再写 ``schema``、``tool``、``created_utc`` 或 ``files``。

## 复现入口

计算流程的顺序如下，命令与参数见各脚本的模块说明：

1. ``crtbp_family.py``：CR3BP 族与共振图。
2. ``seed_pipeline.py``：种子映射与局部筛选。
3. ``ephem_dro_reference.py``：参考轨道与长窗口频谱。
4. ``floquet_start.py``：起始变换，输入参考轨道与频谱的结果文件目录。
5. ``long_term_b.py``：长期准 Floquet 变换 B(t) 与常数标准形，输入起始变换与参考轨道的 manifest。
6. ``ephem_dro_torus.py``：拟周期环面，输入参考轨道与频谱的结果文件目录。
7. ``six_parameter.py``：六参数表征，输入长期准 Floquet 变换 B(t) 与环面的 manifest。
8. ``s46m_proximity_comparison.py``：抵近观测对比，输入长期准 Floquet 变换 B(t)、环面与六参数的 manifest。
9. ``s46b_pipeline.py``：S46b 整条计算流程，结果文件按阶段分目录。

``modal_projection_newton.py``、``b_gauge.py`` 与 ``dro_family_scan.py`` 也导入本包，入口分别见
各自的模块说明。

## 测试

- ``tests/tools/test_dro_model.py``：manifest 与数据类的单元回归，含缺字段、旧字段、
  版本与校验和错误路径。
- ``tests/tools/test_dro_model_artifacts.py``：真实结果文件的完整流程核对，夹具在
  ``tests/tools/fixtures/dro_model``，来源见该目录的 README。
- ``tests/tools/test_dro_model_lattice.py``：格点分类与 NAFF 的解析信号回归。
