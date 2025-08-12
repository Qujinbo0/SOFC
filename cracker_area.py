import numpy as np
from CoolProp.CoolProp import PropsSI


'''通过牛顿法求解不同氨裂解率下的氨催化裂解器的换热管长度'''



def cracker_area(L,x,flowrates, flowrates_ext, T_r0, T_gN,a):
    d_in = 0.005  # 内径 m
    def cracker(L, flowrates, flowrates_ext, T_r0, T_gN):
        N = 1000   # 网格数量
        dx = L / N
        d_out = 0.01  # 外壳径 m
        delta_wall = 0.0005  # 管壁厚度 m
        delta_cat = 0.0005  # 催化剂厚度 m

        components = ['Ammonia', 'Hydrogen', 'Nitrogen']
        components_ext = ['Oxygen', 'Nitrogen', 'Water']

        def cp_mixture(T, P, components, mass_flows):
            """
            计算氨气、氢气、氮气、水混合物的质量比热容 (J/kg/K)
            """
            m_total = sum(mass_flows)
            cp_mix = 0.0
            for i, comp in enumerate(components):
                cp_i = PropsSI("C", "T", T, "P", P, comp)  # J/kg/K
                wi = mass_flows[i] / m_total              # 质量分数
                cp_mix += wi * cp_i
            return cp_mix

        def heat_reaction(T):
            return 40265.095 + 24.23214 * T - 0.00946 * T ** 2

        def crack_rate(T,V,c_NH3):
            """
            经验裂解率模型
            T 反应温度
            V 催化剂体积
            """
            return 3.2e6 * np.exp(-62 / 8.314e-3/ T) * c_NH3 * V

        def U_total(T_in, P_in, d_in, d_out,
                                     components, flowrates,
                                     T_ext, P_ext, delta_wall, delta_cat,
                                     components_ext, flowrates_ext):
            """
            计算总传热系数 U_total（W/m²·K），以内管内径为基准。

            参数：
            - T_in, P_in: 内管温度 (K)、压力 (Pa)
            - d_in: 内管外径 (m)
            - d_out: 外壳程内径 (m)
            - components, flowrates: 内部气体组分和质量流量 (kg/s)
            - T_ext, P_ext: 外部气体温度/压力
            - delta_wall: 管壁厚度 (m)
            - delta_cat: 催化层厚度 (m)
            - components_ext, flowrates_ext: 外部气体组分和质量流量

            返回：
            - U_total: 总传热系数 W/m²·K
            """

            # === 管内气体热物性计算 ===
            m_total = sum(flowrates)
            w = [m / m_total for m in flowrates]
            rho_inv = mu_mix = k_mix = cp_mix = 0.0
            for i, comp in enumerate(components):
                wf = w[i]
                rho = PropsSI("D", "T", T_in, "P", P_in, comp)
                mu = PropsSI("V", "T", T_in, "P", P_in, comp)
                k = PropsSI("L", "T", T_in, "P", P_in, comp)
                cp = PropsSI("C", "T", T_in, "P", P_in, comp)
                rho_inv += wf / rho
                mu_mix += wf * mu
                k_mix += wf * k
                cp_mix += wf * cp
            rho_mix = 1.0 / rho_inv

            d_inner_flow = d_in - 2 * delta_cat
            A_in = np.pi * d_inner_flow ** 2 / 4
            u = m_total / (rho_mix * A_in)
            Re_i = rho_mix * u * d_inner_flow / mu_mix
            Pr_i = cp_mix * mu_mix / k_mix
            Nu_i = 3.66 if Re_i < 2300 else 0.023 * Re_i ** 0.8 * Pr_i ** 0.4
            h_i = Nu_i * k_mix / d_inner_flow

            # === 管外气体热物性计算 ===
            m_ext = sum(flowrates_ext)
            w_ext = [m / m_ext for m in flowrates_ext]
            rho_inv = mu_ext = k_ext = cp_ext = 0.0
            for i, comp in enumerate(components_ext):
                wf = w_ext[i]
                rho = PropsSI("D", "T", T_ext, "P", P_ext, comp)
                mu = PropsSI("V", "T", T_ext, "P", P_ext, comp)
                k = PropsSI("L", "T", T_ext, "P", P_ext, comp)
                cp = PropsSI("C", "T", T_ext, "P", P_ext, comp)
                rho_inv += wf / rho
                mu_ext += wf * mu
                k_ext += wf * k
                cp_ext += wf * cp
            rho_ext = 1.0 / rho_inv

            d_outer_flow = d_in + 2 * delta_wall
            A_ext = np.pi * (d_out ** 2 - d_outer_flow ** 2) / 4
            u_ext = m_ext / (rho_ext * A_ext)
            Re_o = rho_ext * u_ext * d_outer_flow / mu_ext
            Pr_o = cp_ext * mu_ext / k_ext
            Nu_o = 3.66 if Re_o < 2300 else 0.023 * Re_o ** 0.8 * Pr_o ** 0.3
            h_o = Nu_o * k_ext / d_outer_flow

            # === 对流热阻 ===
            R_conv = 1 / h_i + d_inner_flow / (d_outer_flow * h_o)

            # === 导热热阻（含催化层和管壁） ===
            k_wall = 45.0
            k_cat = 2.6
            d_mid = d_in - 2 * delta_wall
            d_o = d_mid + 2 * delta_cat
            R_wall = np.log(d_o / d_in) / k_wall
            R_cat = np.log(d_in / d_mid) / k_cat
            R_cond = R_wall * d_in + R_cat * d_mid

            # === 总热阻与传热系数 ===
            R_total = R_conv + R_cond
            U_total = 1 / R_total

            return U_total

        # 初始化数组
        T_r = np.zeros(N+1)
        T_g = np.zeros(N+1)
        NH3 = np.zeros(N+1)
        N2 = np.zeros(N+1)
        H2 = np.zeros(N+1)
        T_r[0] = T_r0
        T_g[0] = T_gN
        NH3[0] = flowrates[0]
        H2[0] = flowrates[1]
        N2[0] = flowrates[2]


        Q_list = []
        Q_rxn_list = []
        chi_list = []

        # 正向递推：反应侧 0→N，废气侧 N→0
        for i in range(N-1):

            U = U_total(T_r[i], 1.01325E5, d_in, d_out,
                        components, flowrates,
                        T_g[i], 1.01325E5, delta_wall, delta_cat,
                        components_ext, flowrates_ext)

            A = np.pi * (d_in - 2 * delta_cat) * dx
            Q = U * A * (T_g[i] - T_r[i])


            c_NH3 = (NH3[i] / 0.017031) / (NH3[i] / 0.017031 + H2[i] / 0.002016 + N2[i] / 0.028014)
            V_cat = np.pi * ((d_in / 2) ** 2 - (d_in / 2 - delta_cat) ** 2) * dx
            chi = crack_rate(T_r[i],V_cat,c_NH3)
            Q_rxn = chi * heat_reaction(T_r[i])
            Q_gas_r = Q - Q_rxn


            # 物质变化
            NH3[i+1] = NH3[i] - min(NH3[i], chi * 0.017)
            H2[i+1] = H2[i] + min(NH3[i] * 3 / 17, chi * 0.003)
            N2[i+1] = N2[i] + min(NH3[i] * 14 / 17, chi * 0.014)

            # 反应侧出口
            T_r[i+1] = T_r[i] + Q_gas_r / (sum(flowrates) * cp_mixture(T_r[i], 1.01325E5, components, [NH3[i+1], H2[i+1], N2[i+1]]))


            # 废气侧出口（逆流，赋值给 N - (i+1)）
            T_g[i+1] = T_g[i] + Q / (sum(flowrates_ext) * cp_mixture(T_g[i], 1.01325E5, components_ext, flowrates_ext))
        T_r = T_r[:-1]
        T_g = T_g[:-1]
        NH3 = NH3[:-1]
        H2 = H2[:-1]
        N2 = N2[:-1]
        return (NH3[0] - NH3[-1]) / NH3[0]



    if a == 0:


        while True:
            fL_dfL = (cracker(L, flowrates, flowrates_ext, T_r0, T_gN) - x) * 0.1 / (
                        (cracker(L + 0.1, flowrates, flowrates_ext, T_r0, T_gN) - x) - (
                            cracker(L, flowrates, flowrates_ext, T_r0, T_gN) - x))
            L = L - fL_dfL
            if abs(cracker(L, flowrates, flowrates_ext, T_r0, T_gN) - x) < 0.001:
                break
        return L * d_in * np.pi

    elif a == 1:
        return L * d_in * np.pi
    else:
        return cracker(L, flowrates, flowrates_ext, T_r0, T_gN)



if __name__ == '__main__':
    L = 11
    x = 1
    a = 1
    flowrates = [3.273423757953129e-05, 4.1725746797487846e-06, 0]
    flowrates_ext = [3.547657670920397e-05, 0.0003086791179124465, 2.379322088755506e-05]
    T_r0 = 414.15
    T_gN = 841.4233897985939
    print(cracker_area(L,x,np.array(flowrates), np.array(flowrates_ext), T_r0, T_gN,a))