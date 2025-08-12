import numpy as np

# 通用常数


def membrane_area(
    m_dot_H2,
    m_dot_N2,
    m_dot_H2O,
    P_m=9.8e-7,          # 膜渗透率，单位 mol·m⁻²·s⁻¹·Pa⁻⁰·⁵（示例值）
    p_ret=4e5,           # 保留端氢分压，Pa（4 bar）
    p_perm=1e5,          # 渗透端氢分压，Pa（1 bar，真空抽吸可更低）
    n=0.5                # Sievert 指数
):
    """
    计算钯基膜所需面积。

    参数：
      m_dot_H2  (float): 氢气质量流量 (kg/s)
      m_dot_N2  (float): 氮气质量流量 (kg/s)  —— 本函数未直接使用，仅保留以备扩展
      m_dot_H2O (float): 水蒸气质量流量 (kg/s) —— 本函数未直接使用，仅保留以备扩展
      P_m       (float): 膜渗透率 mol·m⁻²·s⁻¹·Pa⁻ⁿ
      p_ret     (float): 保留侧氢分压 Pa
      p_perm    (float): 渗透侧氢分压 Pa
      n         (float): 分压指数

    返回：
      A (float): 需要的膜面积，单位 m²
    """

    MOLAR_MASS = {
        'H2': 2.016e-3,  # kg/mol
        'N2': 28.0134e-3,  # kg/mol
        'H2O': 18.01528e-3  # kg/mol
    }
    # 1. 计算氢气物质的量流率 (mol/s)
    mol_dot_H2 = m_dot_H2 / MOLAR_MASS['H2']

    # 2. 计算单位面积通量 J_H2 (mol·m⁻²·s⁻¹)
    J_H2 = P_m * (p_ret**n - p_perm**n)

    # 3. 计算所需膜面积 A = 总通量 / 单位面积通量
    A = mol_dot_H2 / J_H2

    return A

if __name__ == "__main__":
    # 示例输入：1×10⁻⁴ kg/s H2，0.5×10⁻³ kg/s N2，1×10⁻³ kg/s H2O
    m_H2  = 1.0e-5
    m_N2  = 5.0e-4
    m_H2O = 1.0e-3

    area = membrane_area(m_H2, m_N2, m_H2O)
    print(f"所需钯基膜面积约为：{area:.3f} m²")
