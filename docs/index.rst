e2m2e 文档
==========

e2m2e（Earth to Moon, Moon to Earth）是地月空间算法工具集，覆盖 CR3BP
任务轨道与轨道族、星历传播、转移设计、轨道保持、时空坐标转换、轨道库与
地月空间分区分析，数值内核用 Rust 实现（PyO3 扩展），Python 侧负责算法
编排与接口层。

站点分两层：指南层按任务组织六页，从第一条收敛轨道走到研究级能力，参考层
由 sphinx-autoapi 从源码 docstring 静态生成，给出接口与模型的签名和字段。
第一次来从 :doc:`guide/getting-started` 看起，查签名、单位与字段去
:doc:`reference/index`。

.. toctree::
   :maxdepth: 2
   :caption: 目录:

   guide/concepts
   guide/getting-started
   guide/orbit-workflow
   guide/transfer-design
   guide/catalog-and-spatiography
   guide/research-capabilities
   reference/index
   glossary

引用
----

如果 e2m2e 对你的研究有帮助，请引用：

.. parsed-literal::

   @software{e2m2e,
     title = {e2m2e: Earth to Moon, Moon to Earth Transfer Orbit Design Library},
     author = {ouyangjiahong},
     email = {ouyangjiahong22@nudt.edu.cn},
     url = {https://jihulab.com/cislunarspace/e2m2e},
     version = {|version|},
     year = {2026},
   }

许可证
------

e2m2e 以内部专有许可发布，不是开源软件，条款见随本站发布的
:download:`LICENSE <../LICENSE>`。2026-11-04 之前公开发布的版本仍按发布时的
Apache-2.0 授权。二进制发行版包含的第三方组件按其各自许可证授权，清单见
:download:`NOTICE <../NOTICE>`：

- CSPICE Toolkit，NASA JPL／NAIF 开发并提供。
- Lambert 求解器，移植自 Fortran-Astrodynamics-Toolkit（BSD-3-Clause）。
- 水平集内核，派生自 ToolboxLS（ACM 非商业许可）。

索引与表格
==========

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
