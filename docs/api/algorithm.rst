算法层参考
==========

算法层（``e2m2e.algorithm``）不进自动 API 参考，原因见
:doc:`coverage`。本页补足对外承诺的三块能力的入口说明、参数口径与适用边界。
函数签名与字段语义以源码 docstring 为准，接口层等价调用见
:doc:`/tutorials/index`。

三块对外能力的判定依据是它们有稳定的进程内入口、有定义级验收量，并且示例
脚本可独立运行。对外指进程内 import 可用，不承诺进入工具面：MCP、CLI 与
sidecar 的工具清单里没有这三块能力。它们属研究级能力，调用方须自备种子轨道
并对收敛状态做判断。其余算法包按既有页面覆盖或内部能力处理，归类见
:doc:`coverage`。

不变环面（``e2m2e.algorithm.torus``）
-------------------------------------

在周期轨道邻域构造频闪映射的不变闭曲线或二维不变曲面，输出相位网格状态、
旋转数与第二周期，并沿族做伪弧长延拓。决策与验收口径见 ADR 0063（一维）
与 ADR 0069（三维）。

一维入口：

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - 入口
     - 作用
   * - ``construct_invariant_torus(orbit, amplitude, ...)``
     - 以种子周期轨道与目标振幅构造不变闭曲线，返回 ``InvariantTorus``
   * - ``continue_invariant_torus(seed, orbit, ...)``
     - 以收敛环面为种子做伪弧长延拓，返回 ``TorusContinuationResult``
   * - ``evaluate_torus_curve(curve_states, phases)``
     - 在任意相位处对闭曲线做带限插值
   * - ``invariance_residual``、``conjugacy_residual``
     - 不变性与共轭性两项定义级残差
   * - ``torus_long_time_distance``
     - 多周期传播后到环面的最大距离
   * - ``central_multiplier_pair``
     - 从单值矩阵谱选取环面生长方向的中心乘子对

三维入口是 ``construct_invariant_torus_3d`` 与 ``continue_invariant_torus_3d``，
诊断对应 ``invariance_residual_3d``、``conjugacy_residual_3d``、
``torus3d_long_time_distance``，结果类型为 ``InvariantTorus3D`` 与
``TorusContinuation3DResult``。

参数口径：

- 一维 ``amplitude`` 是环面相对种子轨道的最大法向偏离，单位月球距离。生长
  方向取 ``growth_direction="in_plane"`` 时改按所选中心乘子对平面内的最大位置
  偏离度量。
- 三维 ``amplitudes`` 是 ``(w_xy, w_z)`` 两个平均振幅，不是最大偏离。最大
  偏离由 ``max_deviations`` 单独报告，是诊断量。
- ``n_points`` 须为不小于 9 的奇数，偶数网格含不可一致旋转的 Nyquist 模。
  三维网格两个方向同上。
- ``rotation_number``（三维为 ``rotation_numbers``）是频闪映射每次推进的辐角，
  ``second_period_days`` 由它换算。
- 收敛失败以状态三元组返回，``message`` 给出结局。确定性输入错误抛
  ``TorusError``，包括振幅非正、网格点数不合、生长方向取值不合与种子缺周期。

已知边界，按 #842 与 #884 的标定记录：

- 17 点网格覆盖到 1e-2 量级的法向振幅。论文用的 0.031 量级需要 33 点网格。
  振幅超出网格频带时构造停在残差地板并如实返回不收敛。
- 平面 DRO 存在双中心乘子对形态，法向族扭转极缓，可能到不了低阶共振。要
  穿越 3:8 共振得改用面内生长种子与共振邻接种子。
- 三维 33 乘 33 网格的单次构造耗时以小时计，默认示例用 9 乘 9。

示例见 :doc:`/examples/torus`，覆盖一维构造、族延拓与三项诊断。三维构造见
:doc:`/examples/torus-3d`，覆盖双振幅构造与方向延拓。

邻域相对运动与编队设计（``e2m2e.algorithm.proximity``）
--------------------------------------------------------

相对运动的领域算法，属算法层能力，不设任务级工具，进程内直接 import。工具
面归属的决策见 ADR 0043 的修订，未设工具的理由见
``.out-of-scope/relative-motion-tool-face.md``。术语见术语表的邻域相对运动与
远距离有界编队两节。

入口按功能分组：

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - 入口
     - 作用
   * - ``RelativeDynamics``、``RelativeState``、``TargetOrbit``、``TargetFrame``
     - 参考体 LVLH 口径的相对运动积分，含 RLM、Encke 与状态换算
   * - ``FloquetModeSet``、``floquet_modes``、``build_nominal_orbit``
     - 周期轨道的 Floquet 模态基础解集与有界子空间
   * - ``modal_basis_at``、``dual_basis``、``invert_modal_basis``
     - 相位处的模态基、对偶基与基变换
   * - ``phasing_search``
     - 调相机动搜索，返回 ``PhasingSolution``
   * - ``multi_impulse_relative``、``circular_reference_nodes``、
       ``safe_transfer_reference_nodes``
     - 多脉冲相对转移编排与安全转移参考曲线
   * - ``check_passive_safety``、``max_collision_probability``
     - 保持点被动安全与碰撞概率
   * - ``formation_crlb``
     - 设计期距离观测可达精度
   * - ``design_bounded_formation``
     - 以环面族为参考的多星有界编队设计，返回 ``BoundedFormationDesign``
   * - ``relative_distance_tier``
     - 按相对距离与尺度之比返回 near、mid、far 三档

边界：``design_bounded_formation`` 要求环面族已收敛，长度与速度按 CR3BP 无量
纲单位，长时窗口缺省 60 天。星对距离包络是名义环面参考轨迹上的统计量，插入
脉冲按目标环面点相对种子轨道的速度计算，不把相对速度清零。示例
:doc:`/examples/formation`。

轨道分类（``e2m2e.algorithm.orbit_taxonomy``）
----------------------------------------------

对一条轨迹推断族标签，与设计时已知族标签是相反方向的问题，两者经 ADR 0042
的映射表对齐。43 标签表自 ADR 0044 起是数据层静态参考数据。

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - 入口
     - 作用
   * - ``classify_orbit(states, times=None, *, period=None, mu=None, frame=..., ...)``
     - 分类主入口，返回 ``TaxonomyResult``
   * - ``TAXONOMY``、``TAXONOMY_BY_CANONICAL``
     - 标签表与按规范标签索引的映射
   * - ``label_legend``
     - 标签图例，按规范标签给类别与各判别字段
   * - ``parse_taxonomy_label``
     - 解析规范标签字符串
   * - ``TaxonomyLabel``、``TaxonomyResult``、``TaxonomyCategory``、
       ``Hemisphere``、``ResonanceDirection``
     - 标签与结果类型
   * - ``LOW_MOON_RHO_MAX_DU``
     - 月心距离判据的阈值常量

边界：``frame="synodic_barycentric_nd"`` 接受无量纲会合系状态。周期要求在
缺省的 ``periodicity="periodic"`` 下成立，共三条：单点输入必须给 ``period``，
多点输入在 ``times`` 缺省时同样必须给 ``period``，给了等长 ``times`` 时可由
它推周期。
``frame="gcrs_km"`` 接受地心惯性状态，至少两点，必须同时给以秒为单位且严格
递增的 ``times`` 与月球 GCRS 状态序列。未归类是合法输出，
此时 ``labels`` 为空或 ``orbit_class`` 为空并附原因，非法输入与最小形态传播
失败才返回 FAILED 状态。示例 :doc:`/examples/taxonomy`。

内部能力
--------

以下算法包不进对外文档，入口说明以源码 docstring 为准。标准形、水平集值
函数、不变流形与稳定性指数在术语表有词条，其余由其调用方的页面覆盖。

- ``normal_form`` 与 ``normal_form.coord_trans``：标准形化简流水线，可选依赖
  ``[normal-form]``。
- ``levelset``：水平集值函数的高阶查询接口。
- ``manifold``：不变流形与庞加莱截面。
- ``stability``：单值矩阵谱运算、稳定性指数与临界判据。
- ``solver``：打靶与微分修正内核。
- ``family.strategies``：族行走策略。
