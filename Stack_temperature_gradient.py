from Electrochemical_model import SOFC_electro as se
import numpy as np
import pandas as pd


def compute_temperature(I, cr, uf, er, rr):
    T_c_in = 1023.15
    T_a_in = 1023.15
    m = (0.017 * I * 0.01 * 30) / (3 * 96485 * uf) * (1 - rr * (1 - uf))
    m_NH3_in = m * (1 - cr)  # 阳极氨气输入流量 (kg/s)
    m_H2_in = m * 3 / 17 * (cr + rr * (1 - uf) * (1 - cr)) / (1 - rr * (1 - uf))  # 阳极氢气输入流量 (kg/s)
    m_N2_in_an = m * 14 / 17 * cr  # 阳极氮气输入流量 (kg/s)
    m_H2O_in = 0  # 阳极水输入流量 (kg/s)
    # 空气测输入流量
    m_O2_in = m * 23.99808 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氧气输入流量 (kg/s)
    m_N2_in_ca = m * 79.44192 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氮气输入流量 (kg/s)
    L_cell = 0.1  # m,电池片边长
    Nx = 114
    Ny = Nx
    # 初始化
    T = np.ones((Nx + 1, Ny + 1)) * 1023.15
    m_H2 = np.zeros((Nx + 1, Ny + 1))
    m_N2_an = np.zeros((Nx + 1, Ny + 1))
    m_H2O = np.zeros((Nx + 1, Ny + 1))
    m_NH3 = np.zeros((Nx + 1, Ny + 1))
    m_O2 = np.zeros((Nx + 1, Ny + 1))
    m_N2_ca = np.zeros((Nx + 1, Ny + 1))
    R_cra = np.zeros((Nx + 1, Ny + 1))
    Qr = np.zeros((Nx + 1, Ny + 1))
    Qw = np.zeros((Nx + 1, Ny + 1))
    # 边界条件
    T[0, :] = T_c_in
    T[:, 0] = T_a_in
    m_H2[:, 0] = m_H2_in / Nx
    m_N2_an[:, 0] = m_N2_in_an / Nx
    m_H2O[:, 0] = 0
    m_NH3[:, 0] = m_NH3_in / Nx
    m_O2[0, :] = m_O2_in / Ny
    m_N2_ca[0, :] = m_N2_in_ca / Ny

    # 分压力
    n_N2_an = m_N2_an / 0.028
    n_H2 = m_H2 / 0.002
    n_NH3 = m_NH3 / 0.017
    n_H2O = m_H2O / 0.018
    P_NH3 = np.zeros((Nx + 1, Ny + 1))
    P_H2 = np.zeros((Nx + 1, Ny + 1))

    # 电堆散热系数
    h_loss_eff = 0.010337 / Nx / Ny

    # 焓系数计算(比热容)
    def h_an(NH3, H2, N2, H2O):
        return (NH3 * 3.68 + H2 * 14.36 + N2 * 1.09 + H2O * 3.76) * 1000

    def h_ca(O2, N2):
        return (N2 * 1.09 + O2) * 1000

    dx = L_cell / Nx
    dy = L_cell / Ny
    dA = dx * dy
    # 逐点计算（沿 x 正向，y 正向）
    V = 0
    for j in range(0, Nx + 1):
        for i in range(0, Ny + 1):
            T[i, j] = 1073.15
            # 氨气转化率

            # 输入质量流率和加权温度
            if j == 0:
                n_N2_an[i, j] = m_N2_an[i, j] / 0.028
                n_H2[i, j] = m_H2[i, j] / 0.002
                n_NH3[i, j] = m_NH3[i, j] / 0.017
                n_H2O[i, j] = m_H2O[i, j] / 0.018
                P_NH3[i, j] = n_NH3[i, j] / (n_N2_an[i, j] + n_H2[i, j] + n_NH3[i, j] + n_H2O[i, j] + 1e-12) * 101325
                P_H2[i, j] = n_H2[i, j] / (n_N2_an[i, j] + n_H2[i, j] + n_NH3[i, j] + n_H2O[i, j] + 1e-12) * 101325
                R_cra[i, j] = 98.4 * 0.97 * np.exp(-1.2e5 / 8.314 / T[i, j]) * P_NH3[i, j] ** 0.69 * (
                        P_H2[i, j] + 750) ** -0.39 * dA * 30 * 450

                # 阳极
                if R_cra[i, j] > m_NH3[i, j] / 0.017:
                    R_cra[i, j] = m_NH3[i, j] / 0.017
                m_H2[i, j] = max(m_H2[i, j] - I * dA * 0.001 / 96485 * 30 + R_cra[i, j] * 0.003, 0)
            if i == 0:
                m_O2[i, j] = m_O2[i, j] - I * dA * 0.008 / 96485 * 30
                # m_N2_ca[i, j] = m_N2_ca[i, j]

            if j != 0:
                n_N2_an[i, j - 1] = m_N2_an[i, j - 1] / 0.028
                n_H2[i, j - 1] = m_H2[i, j - 1] / 0.002
                n_NH3[i, j - 1] = m_NH3[i, j - 1] / 0.017
                n_H2O[i, j - 1] = m_H2O[i, j - 1] / 0.018
                P_NH3[i, j - 1] = n_NH3[i, j - 1] / (
                            n_N2_an[i, j - 1] + n_H2[i, j - 1] + n_NH3[i, j - 1] + n_H2O[i, j - 1] + 1e-12) * 101325
                P_H2[i, j - 1] = n_H2[i, j - 1] / (
                            n_N2_an[i, j - 1] + n_H2[i, j - 1] + n_NH3[i, j - 1] + n_H2O[i, j - 1] + 1e-12) * 101325
                R_cra[i, j - 1] = 98.4 * 0.97 * np.exp(-1.2e5 / 8.314 / T[i, j - 1]) * P_NH3[i, j - 1] ** 0.69 * (
                        P_H2[i, j - 1] + 750) ** -0.39 * dA * 30 * 450

                # 阳极
                m_H2O[i, j] = m_H2O[i, j - 1] + I * dA * 0.009 / 96485 * 30
                m_NH3[i, j] = max(m_NH3[i, j - 1] - R_cra[i, j - 1] * 0.017, 0)
                m_N2_an[i, j] = m_N2_an[i, j - 1] + R_cra[i, j - 1] * 0.014
                if R_cra[i, j - 1] > m_NH3[i, j - 1] / 0.017:
                    R_cra[i, j - 1] = m_NH3[i, j - 1] / 0.017
                m_H2[i, j] = max(m_H2[i, j - 1] - I * dA * 0.001 / 96485 * 30 + R_cra[i, j - 1] * 0.003, 0)
            if i != 0:
                # 阴极
                m_O2[i, j] = m_O2[i - 1, j] - I * dA * 0.008 / 96485 * 30
                m_N2_ca[i, j] = m_N2_ca[i - 1, j]

            # 热计算

            if i != 0 and j != 0:
                h_mass = h_an(m_NH3[i, j - 1], m_H2[i, j - 1], m_N2_an[i, j - 1], m_H2O[i, j - 1]) * T[i, j - 1] + h_ca(
                    m_O2[i - 1, j], m_N2_ca[i - 1, j]) * T[i - 1, j]
                part_voltage = se((T[i, j - 1] + T[i - 1, j]) / 2, m_H2[i, j - 1], m_NH3[i, j - 1], m_N2_an[i, j - 1],
                                  m_H2O[i, j - 1], m_O2[i - 1, j], m_N2_ca[i - 1, j], I).actual_voltage()
                h_ele = (1.2722 * 30 - part_voltage) * I * dA
                h_cra = R_cra[i, j - 1] * (40265.095 + 24.23214 * T[i, j - 1] - 0.00946 * T[i, j - 1] ** 2)
                T[i, j] = ((h_mass + h_ele - h_cra - h_loss_eff * ((T[i, j - 1] + T[i - 1, j]) / 2 - 303.15))
                           / (h_an(m_NH3[i, j], m_H2[i, j], m_N2_an[i, j], m_H2O[i, j]) + h_ca(m_O2[i, j],
                                                                                               m_N2_ca[i, j])))


    # 假设 T 是形状为 (ny, nx) 的温度数组，单位 K
    # 电池片物理尺寸
    Lx, Ly = 0.1, 0.1

    ny, nx = T.shape
    # 计算网格间距（假设两端点都包含在网格中，均匀分布）
    dx = Lx / (nx - 1)
    dy = Ly / (ny - 1)

    # 计算各点的空间梯度 dT/dy, dT/dx
    dT_dy, dT_dx = np.gradient(T, dy, dx)

    # 梯度模长
    grad_mag = np.hypot(dT_dx, dT_dy)

    # 最大梯度
    max_grad = np.max(grad_mag)


    return max_grad / 100


# 示例用法
if __name__ == '__main__':

    import os

    # 获取脚本所在目录
    folder = os.path.dirname(os.path.abspath(__file__))
    input_file = os.path.join(folder, '_____________________4000_______________.xlsx')

    # 读取 Excel
    df = pd.read_excel(input_file)

    # 检查必要列
    required = ['current', 'rr', 'cr', 'er', 'uf']
    for col in required:
        if col not in df.columns:
            raise KeyError(f"输入表缺少必需列: {col}")

    # 逐行计算并写入新列
    results = []
    for i, row in df.iterrows():
        result = compute_temperature(row['current'], row['cr'], row['uf'], row['er'], row['rr'])
        print(result)
