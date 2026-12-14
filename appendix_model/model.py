"""解析7：追熟の数値モデル。

土台は P29（Hertog ら 2016）の軟化モデル。
    Enz + CW  --kp-->  Enz                  （酵素による細胞壁の分解）
    Pre + Enz --ka-->  2 Enz                （自己触媒的な活性化）
    Pre + C2H4 --ke--> Enz + C2H4           （外から与えたエチレンによる活性化）
    Enz       --ki-->  Pre                  （不活性化）
    硬度 F = CW + Ffix,   Enz + Pre = 100
    k = k_ref * exp(Ea/R * (1/Tref - 1/T)),  Tref = 5°C

このモデルは温度が高いほど速く進むだけなので、5〜10°Cで速くなる「低温追熟」を表せません。
また硬度だけで、糖度（SSC）がありません。そこで2つを足します。

  (A) 低温による活性化（エチレン非依存）
        Pre --k_lt(T)--> Enz,   k_lt(T) = k_lt_max * exp(-((T - T_opt)/width)^2 / 2)
      5〜10°C あたりに山を持つ活性化。1-MCP では止まらない（P21・P23 の観察）。

  (B) 糖化（デンプン → 糖）のモジュール
        アミラーゼ系 Amy にも同じ形の活性化（基礎・自己触媒・エチレン・低温）を置き、
        デンプン S（収穫時を 1）を  dS/dt = -ks * Amy * S  で減らす。
        SSC = SSC0 + dSSC * (1 - S)
      低温による活性化の山（T_opt_a, width_a）は軟化と別に推定できる
      → 「軟化と糖化を温度で切り離せるか」をパラメータの違いとして調べられる。

1-MCP の扱い：自己触媒の項（内生エチレンの正のフィードバックに相当）に (1 - mcp_block) を掛ける。
外部エチレンの項は 1-MCP 処理中は 0 とする。

温度・エチレン・1-MCP は時間の関数（Schedule）で与えるので、途中で温度を切り替える計算ができます。
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

R_GAS = 8.314
T_REF = 278.15  # 5°C

# P29 の推定値（表2）。単位は 1/日、活性化エネルギーは J/mol
HERTOG_2016 = dict(
    kp=0.00092, ka=0.0079, ke=1.1, ki=0.45,
    Ea_p=100000.0, Ea_a=94000.0, Ea_e=0.0, Ea_i=110000.0,
    Ffix=3.2,
)


def arrhenius(k_ref: float, Ea: float, T_c: float) -> float:
    return k_ref * np.exp(Ea / R_GAS * (1.0 / T_REF - 1.0 / (T_c + 273.15)))


def bell(T_c: float, k_max: float, T_opt: float, width: float) -> float:
    return k_max * np.exp(-0.5 * ((T_c - T_opt) / max(width, 1e-6)) ** 2)


@dataclass
class Params:
    # 軟化（P29 の初期値）
    kp: float = HERTOG_2016["kp"]
    ka: float = HERTOG_2016["ka"]
    ke: float = HERTOG_2016["ke"]
    ki: float = HERTOG_2016["ki"]
    Ea_p: float = HERTOG_2016["Ea_p"]
    Ea_a: float = HERTOG_2016["Ea_a"]
    Ea_e: float = HERTOG_2016["Ea_e"]
    Ea_i: float = HERTOG_2016["Ea_i"]
    Ffix: float = 2.0            # 最後に残る硬度（N）。測り方で変わるので推定する
    Enz0: float = 5.0            # 収穫時の活性酵素（熟度の指標、0〜100）
    # (A) 低温活性化（軟化）
    klt: float = 0.0             # 山の高さ（1/日）
    T_opt: float = 8.0           # 山の中心（°C）
    width: float = 4.0           # 山の幅（°C）
    # 1-MCP
    mcp_block: float = 0.9       # 1-MCP で自己触媒が何割止まるか
    # (B) 糖化
    kb_a: float = 0.0            # アミラーゼ系の基礎活性化（Arrhenius、Ea_a を共用）
    ka_a: float = 0.0079         # アミラーゼ系の自己触媒
    ke_a: float = 1.1            # アミラーゼ系のエチレン活性化
    ki_a: float = 0.45
    klt_a: float = 0.0
    T_opt_a: float = 8.0
    width_a: float = 4.0
    ks: float = 0.001            # デンプン分解の速さ（1/日/酵素量）
    Ea_s: float = 60000.0
    Amy0: float = 5.0
    dSSC: float = 8.0            # デンプンが全部分解したときの SSC 増加（%）

    def as_dict(self) -> dict:
        return dict(self.__dict__)


@dataclass
class Schedule:
    """時間（日）ごとの温度・エチレン・1-MCP。区切りの日と値のリストで与える（階段状）。"""
    times: list[float] = field(default_factory=lambda: [0.0])
    temps: list[float] = field(default_factory=lambda: [20.0])
    ethylene: list[float] = field(default_factory=lambda: [0.0])    # µL/L（= ppm）
    mcp: list[bool] = field(default_factory=lambda: [False])

    def at(self, t: float) -> tuple[float, float, bool]:
        i = int(np.searchsorted(self.times, t, side="right") - 1)
        i = max(0, min(i, len(self.times) - 1))
        return self.temps[i], self.ethylene[i], self.mcp[i]

    @staticmethod
    def constant(T: float, eth: float = 0.0, mcp: bool = False) -> "Schedule":
        return Schedule([0.0], [T], [eth], [mcp])

    @staticmethod
    def two_phase(T1: float, d_switch: float, T2: float, eth1: float = 0.0, eth2: float = 0.0,
                  mcp1: bool = False, mcp2: bool = False) -> "Schedule":
        return Schedule([0.0, d_switch], [T1, T2], [eth1, eth2], [mcp1, mcp2])

    def breakpoints(self, t_end: float) -> list[float]:
        return sorted({0.0, t_end, *[t for t in self.times if 0 < t < t_end]})


def rhs(t: float, y: np.ndarray, p: Params, sch: Schedule) -> np.ndarray:
    enz, cw, amy, s = y
    pre, pre_a = 100.0 - enz, 100.0 - amy
    T, eth, mcp = sch.at(t)
    auto = 1.0 - (p.mcp_block if mcp else 0.0)
    eth_eff = 0.0 if mcp else eth
    kp = arrhenius(p.kp, p.Ea_p, T)
    ka = arrhenius(p.ka, p.Ea_a, T)
    ke = arrhenius(p.ke, p.Ea_e, T)
    ki = arrhenius(p.ki, p.Ea_i, T)
    d_enz = ka * auto * pre * enz + ke * pre * eth_eff + bell(T, p.klt, p.T_opt, p.width) * pre - ki * enz
    d_cw = -kp * enz * cw
    kb_a = arrhenius(p.kb_a, p.Ea_a, T)
    ka_a = arrhenius(p.ka_a, p.Ea_a, T)
    ke_a = arrhenius(p.ke_a, p.Ea_e, T)
    ki_a = arrhenius(p.ki_a, p.Ea_i, T)
    d_amy = (kb_a + ka_a * auto * amy + ke_a * eth_eff + bell(T, p.klt_a, p.T_opt_a, p.width_a)) * pre_a - ki_a * amy
    d_s = -arrhenius(p.ks, p.Ea_s, T) * amy * s
    return np.array([d_enz, d_cw, d_amy, d_s])


def simulate(p: Params, sch: Schedule, F0: float, SSC0: float, t_eval: np.ndarray) -> dict[str, np.ndarray]:
    """硬度（N）と SSC（%）の時間変化を返す。温度が切り替わる日で区切って積分する。"""
    t_eval = np.asarray(t_eval, dtype=float)
    t_end = float(t_eval.max()) if len(t_eval) else 0.0
    y = np.array([p.Enz0, max(F0 - p.Ffix, 1e-6), p.Amy0, 1.0])
    out_t, out_y = [], []
    bps = sch.breakpoints(t_end)
    for a, b in zip(bps[:-1], bps[1:]):
        te = t_eval[(t_eval >= a) & (t_eval <= b)]
        sol = solve_ivp(rhs, (a, b), y, args=(p, sch), method="LSODA", t_eval=te if len(te) else None,
                        dense_output=True, rtol=1e-6, atol=1e-8, max_step=max((b - a) / 20, 0.05))
        if not sol.success:
            raise RuntimeError(sol.message)
        if len(te):
            out_t.append(sol.t)
            out_y.append(sol.y)
        y = sol.sol(b)            # 区切りの日の状態を次の区間の初期値にする
    if t_end == 0.0 or not out_t:
        out_t, out_y = [np.array([0.0])], [np.array([[p.Enz0], [F0 - p.Ffix], [p.Amy0], [1.0]])]
    t = np.concatenate(out_t)
    Y = np.concatenate(out_y, axis=1)
    _, idx = np.unique(t, return_index=True)
    t, Y = t[idx], Y[:, idx]
    return {"t": t, "firmness": Y[1] + p.Ffix, "SSC": SSC0 + p.dSSC * (1.0 - Y[3]),
            "Enz": Y[0], "Amy": Y[2], "starch": Y[3]}
