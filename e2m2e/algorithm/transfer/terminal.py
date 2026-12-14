"""固定状态转移终端。"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

if TYPE_CHECKING:
    from ..dynamics import CR3BPDynamics


class StateTerminal:
    """以固定状态与时刻表示转移端点。"""

    def __init__(
        self,
        state: npt.ArrayLike,
        time: float,
    ) -> None:
        """初始化。

        Args:
            state: 固定状态向量 ``[x, y, z, vx, vy, vz]``
            time: 固定时刻（仅用于记录，不影响状态提取）
        """
        self.state = np.array(state, dtype=float)
        self.time = float(time)

    def get_initial_state(self) -> npt.NDArray[np.floating]:
        """返回固定状态的副本。"""
        return np.array(self.state, copy=True)

    def get_arrival_state(
        self, t_ins: float, dynamics: CR3BPDynamics
    ) -> tuple[npt.NDArray[np.floating], npt.NDArray[np.floating]]:
        """返回固定状态的位置与速度，忽略到达时刻和动力学对象。"""
        return self.state[:3], self.state[3:6]
