import numpy as np
from CoolProp.CoolProp import PropsSI

def heat_exchanger(
    m_cold: dict,
    m_hot: dict,
    T_ci: float,
    T_co: float,
    T_hi: float,
    T_ho: float,
) -> float:
    """
    计算套管式（双管）换热器所需换热面积 A。

    参数：
      m_cold: 冷侧质量流量字典，键为 CoolProp 流体名称（如 'NH3','H2','Air'），值为 kg/s
      m_hot:  热侧质量流量字典，键为 'N2','O2','H2O','H2'，值为 kg/s
      T_ci: 冷侧入口温度（K）
      T_co: 冷侧出口温度（K）
      T_hi: 热侧入口温度（K）
      T_ho: 热侧出口温度（K）
      Di:    管内径（m）
      Do:    壳程内套管外径（m）
      wall_thickness: 管壁厚度（m）
      k_wall:         管壁导热系数（W/m·K）
      P:     工作压力（Pa），默认为大气压

    返回：
      换热器总换热面积 A（m²）
    """
    Di = 0.005
    Do = 0.01
    wall_thickness = 0.0005
    k_wall = 45
    P = 101325
    # 1. 热负荷 Q（取冷侧吸热量）
    Q_cold = 0.0
    T_c_mean = 0.5 * (T_ci + T_co)
    for fluid, m in m_cold.items():
        cp = PropsSI('Cpmass', 'T', T_c_mean, 'P', P, fluid)
        Q_cold += m * cp * (T_co - T_ci)
    Q = abs(Q_cold)

    # 2. 对数平均温度差 ΔT_lm
    deltaT1 = T_hi - T_co
    deltaT2 = T_ho - T_ci
    if abs(deltaT1 - deltaT2) < 1e-6:
        # 当两端温差几乎相等时退化为算术平均
        deltaT_lm = deltaT1
    else:
        deltaT_lm = (deltaT1 - deltaT2) / np.log(deltaT1 / deltaT2)

    # 3. 管侧传热系数 hi（Dittus–Boelter）
    # 3.1 混合物性能：密度、粘度、导热、比热（按质量分数加权）
    m_c_total = sum(m_cold.values())
    w_c = {f: m / m_c_total for f, m in m_cold.items()}
    rho_c = mu_c = k_c = cp_c = 0.0
    for f, w in w_c.items():
        rho_i = PropsSI('Dmass', 'T', T_c_mean, 'P', P, f)
        mu_i  = PropsSI('VISCOSITY', 'T', T_c_mean, 'P', P, f)
        k_i   = PropsSI('CONDUCTIVITY', 'T', T_c_mean, 'P', P, f)
        cp_i  = PropsSI('Cpmass', 'T', T_c_mean, 'P', P, f)
        rho_c += w * rho_i
        mu_c  += w * mu_i
        k_c   += w * k_i
        cp_c  += w * cp_i

    A_i_flow = np.pi * Di**2 / 4
    u_i = m_c_total / (rho_c * A_i_flow)
    Re_i = rho_c * u_i * Di / mu_c
    Pr_i = cp_c * mu_c / k_c
    Nu_i = 0.023 * Re_i**0.8 * Pr_i**0.4
    h_i  = Nu_i * k_c / Di

    # 4. 壳侧（环形截面）传热系数 ho（亦用 Dittus–Boelter 近似）
    m_h_total = sum(m_hot.values())
    w_h = {f: m / m_h_total for f, m in m_hot.items()}
    rho_h = mu_h = k_h = cp_h = 0.0
    for f, w in w_h.items():
        rho_i = PropsSI('Dmass', 'T', 0.5*(T_hi+T_ho), 'P', P, f)
        mu_i  = PropsSI('VISCOSITY', 'T', 0.5*(T_hi+T_ho), 'P', P, f)
        k_i   = PropsSI('CONDUCTIVITY', 'T', 0.5*(T_hi+T_ho), 'P', P, f)
        cp_i  = PropsSI('Cpmass', 'T', 0.5*(T_hi+T_ho), 'P', P, f)
        rho_h += w * rho_i
        mu_h  += w * mu_i
        k_h   += w * k_i
        cp_h  += w * cp_i

    # 环形截面和水力直径
    A_ann = np.pi*(Do**2 - Di**2)/4
    Dh_o  = Do - Di
    u_o   = m_h_total / (rho_h * A_ann)
    Re_o  = rho_h * u_o * Dh_o / mu_h
    Pr_o  = cp_h * mu_h / k_h
    Nu_o  = 0.023 * Re_o**0.8 * Pr_o**0.3
    h_o   = Nu_o * k_h / Dh_o

    # 5. 总传热系数 U
    R_wall = wall_thickness / k_wall
    U = 1.0 / (1.0/h_i + R_wall + 1.0/h_o)

    # 6. 换热面积 A
    A = Q / (U * deltaT_lm)
    return A

# 示例用法
if __name__ == '__main__':
    m_cold = {'NH3': 9.485128354253673e-05, 'H2': 3.364102616377197e-06}
    m_hot  = {'N2': 9.13594321642147e-06, 'H2O': 6.995906099393689e-06, 'H2': 1.5738389571626247e-06}
    A_req = heat_exchanger(
        m_cold, m_hot,
        T_ci=347.15, T_co=1023.15,
        T_hi=1124.9963420592214, T_ho=357.15,
    )
    print(A_req)
