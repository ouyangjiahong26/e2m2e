参考
====

参考层由 sphinx-autoapi 从源码 docstring 静态生成，构建时不导入模块。入口按
暴露类与算法层分组：``Facade``、``Catalog``、``Spatiography``、``algorithm``。
签名、类型与字段语义的权威来源是源码 docstring 与 Pydantic 模型的
``Field(description=...)``。

.. toctree::
   :maxdepth: 1

   facade
   catalog
   spatiography
   algorithm
   /autoapi/e2m2e/index
