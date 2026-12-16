"""冒烟探针：在装了 wheel 的虚拟环境里调用一次 design_orbit 并输出 JSON。

由 ci/release/smoke.py 复制到临时目录后执行，工作目录也在项目之外，因此
import e2m2e 解析到装好的 wheel，而不是源码树。
"""

from __future__ import annotations

import json
import sys


def main() -> int:
    from e2m2e.api import (
        DesignOrbitRequest,
        default_tool_providers,
        design_orbit,
        tool_inventory,
    )
    from e2m2e.status import ConvergenceState

    request = DesignOrbitRequest.model_validate({"kind": "orbit_design", "orbit_type": "dro"})
    tool_count = len(tool_inventory(default_tool_providers()))
    response = design_orbit(request)
    ok = response.status is ConvergenceState.CONVERGED
    print(
        json.dumps(
            {
                "tool_count": tool_count,
                "status": response.status.name,
                "message": response.message,
                "ok": ok,
            },
            ensure_ascii=False,
        )
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
