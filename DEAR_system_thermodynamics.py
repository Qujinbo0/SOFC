from Energy_model_stack import compute_temperature as ctm
from Electrochemical_model_p import SOFC_electro as sel
from CoolProp.CoolProp import PropsSI
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
'''这个模型完全就是死端再循环模型'''


def DEA_system(current, cr, er, uf):
    area = 0.01  # m2
    rr = 1  # 再循环率
    m = current * area * 0.017 * 30 / 3 / 96485
    '''电堆出入口的组分'''
    m_NH3_in_stack = m * (1 - cr)  # 阳极氨气输入流量 (kg/s)
    m_H2_in_stack = m * 3 / 17 * (cr + rr * (1 - uf) * (1 - cr)) / (1 - rr * (1 - uf))  # 阳极氢气输入流量 (kg/s)
    m_N2_in_an_stack = m * 14 / 17 * cr  # 阳极氮气输入流量 (kg/s)
    m_H2O_in_stack = 0  # 阳极水输入流量 (kg/s)
    # 空气测输入流量
    m_O2_in_stack = m * 23.99808 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氧气输入流量 (kg/s)
    m_N2_in_ca_stack = m * 79.44192 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氮气输入流量 (kg/s)

    m_H2_out_stack = m * 3 * (1-uf) / 17 / (1 - rr * (1 - uf))
    m_H2O_out_stack = m * 27 * uf / 17 / (1 - rr * (1 - uf))
    m_N2_out_an_stack = 14 * m / 17

    m_O2_out_stack = m * 23.99808 / 17 / (er * (1 - rr * (1 - uf))) * (1 - er * uf)
    m_N2_out_ca_stack = m * 79.44192 / 17 / (er * (1 - rr * (1 - uf)))


    '''重整器入口的组分'''
    m_H2_in_crack = m * 3 * (1-uf) / 17 / (1 - rr * (1 - uf)) * rr
    m_NH3_in_crack = m


    # 计算BoP耗功
    '''膜分离泵功率（假设一个比例系数,压比为4）'''
    T_pump_in, P1, P2, n_H2_pump = 99 + 273.15, 1e5, 1e5 * 4, 0.7


    P_H2_pump = (m_H2_out_stack * ((PropsSI('H', 'S', PropsSI('S', 'T', T_pump_in, 'P', P1, 'H2'), 'P', P2, 'H2')
                                    - PropsSI('H', 'T', T_pump_in, 'P', P1, 'H2')) / n_H2_pump)
                 + m_N2_out_an_stack * ((PropsSI('H', 'S', PropsSI('S', 'T', T_pump_in, 'P', P1, 'N2'), 'P', P2, 'N2')
                                         - PropsSI('H', 'T', T_pump_in, 'P', P1, 'N2')) / n_H2_pump))

    m_H2 = m_H2_out_stack
    m_N2 = m_N2_out_an_stack
    m_tot = m_H2 + m_N2
    Y_H2 = m_H2 / m_tot
    Y_N2 = m_N2 / m_tot

    cp_H2 = PropsSI('Cpmass', 'T', T_pump_in, 'P', P1, 'H2')
    cv_H2 = PropsSI('Cvmass', 'T', T_pump_in, 'P', P1, 'H2')
    cp_N2 = PropsSI('Cpmass', 'T', T_pump_in, 'P', P1, 'N2')
    cv_N2 = PropsSI('Cvmass', 'T', T_pump_in, 'P', P1, 'N2')

    cp_mix = Y_H2 * cp_H2 + Y_N2 * cp_N2
    cv_mix = Y_H2 * cv_H2 + Y_N2 * cv_N2
    gamma = cp_mix / cv_mix

    T_pump_out = T_pump_in * (P2 / P1) ** ((gamma - 1) / gamma)

    '''风机功率（假设一个比例系数,在压比为1.1-1.2，等熵效率为0.65时）'''
    coefficient_blower = 3E4 #W/(kg/s)
    P_blower = coefficient_blower * (m_O2_in_stack + m_N2_in_ca_stack)

    '''氨燃料泵功率（假设一个比例系数,常压液氨，压差在12-16bar，效率在0.6-0.7）'''
    coefficient_ammonia_pump = 2E3 #W/(kg/s)
    P_NH3_pump = coefficient_ammonia_pump * m

    # 计算电堆输出功
    voltage = sel(1023.15, m_H2_in_stack, m_NH3_in_stack, m_N2_in_an_stack, m_H2O_in_stack, m_O2_in_stack, m_N2_in_ca_stack, current)
    P_stack = voltage.actual_voltage() * current * area

    # 计算系统热电耦合特性
    heat_for_crack = 2.71E6 * cr * m # W

    h_H2_in_crack_init = PropsSI('H', 'T', T_pump_out, 'P', 101325, 'H2') * m_H2_in_crack
    h_NH3_in_crack_init = PropsSI('H', 'T', 298.15, 'P', 101325, 'NH3') * m_NH3_in_crack
    T_crack_in = 298.15
    h_crack_in = 0
    while (h_H2_in_crack_init + h_NH3_in_crack_init) > h_crack_in:
        T_crack_in += 1
        h_H2_in_crack = PropsSI('H', 'T', T_crack_in, 'P', 101325, 'H2') * m_H2_in_crack
        h_NH3_in_crack = PropsSI('H', 'T', T_crack_in, 'P', 101325, 'NH3') * m_NH3_in_crack
        h_crack_in = h_H2_in_crack + h_NH3_in_crack
    h_H2_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'H2') * m_H2_in_stack
    h_NH3_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'NH3') * m_NH3_in_stack
    h_N2_in_an_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'N2') * m_N2_in_an_stack
    heat_for_anode_preheating = h_N2_in_an_stack + h_NH3_in_stack + h_H2_in_stack - h_H2_in_crack - h_NH3_in_crack

    h_O2_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'O2') * m_O2_in_stack
    h_N2_in_ca_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'N2') * m_N2_in_ca_stack
    h_O2_in_preheater = PropsSI('H', 'T', 298.15, 'P', 101325, 'O2') * m_O2_in_stack
    h_N2_in_ca_preheater = PropsSI('H', 'T', 298.15, 'P', 101325, 'N2') * m_N2_in_ca_stack
    heat_for_cathode_preheating = h_O2_in_stack + h_N2_in_ca_stack - h_O2_in_preheater - h_N2_in_ca_preheater

    '''电堆排气温度'''
    T_anode_out, T_cathode_out = ctm(current,m,cr,uf,er,rr)


    h_O2_ca_out = PropsSI('H', 'T', T_cathode_out, 'P', 101325, 'O2') * m_O2_out_stack
    h_N2_ca_out = PropsSI('H', 'T', T_cathode_out, 'P', 101325, 'N2') * m_N2_out_ca_stack
    h_cath_exh  = h_O2_ca_out + h_N2_ca_out

    h_exh_remain = h_cath_exh - heat_for_cathode_preheating

    m_ca_exh = m_O2_out_stack + m_N2_out_ca_stack
    T_cathode_exhaust_final = T_cathode_out
    while True:
        h_O2_spec = PropsSI('H', 'T', T_cathode_exhaust_final, 'P', 101325, 'O2')
        h_N2_spec = PropsSI('H', 'T', T_cathode_exhaust_final, 'P', 101325, 'N2')
        h_spec    = h_O2_spec * m_O2_out_stack + h_N2_spec * m_N2_out_ca_stack
        if h_spec <= h_exh_remain:
            break
        T_cathode_exhaust_final -= 1.0  # 阴极最终的排气温度


    h_H2_an_exh  = PropsSI('H', 'T', T_anode_out, 'P', 101325, 'H2')  * m_H2_out_stack
    h_H2O_an_exh = PropsSI('H', 'T', T_anode_out, 'P', 101325, 'H2O') * m_H2O_out_stack
    h_N2_an_exh  = PropsSI('H', 'T', T_anode_out, 'P', 101325, 'N2')  * m_N2_out_an_stack
    h_an_exh     = h_H2_an_exh + h_H2O_an_exh + h_N2_an_exh
    Q_an_needed = heat_for_crack + heat_for_anode_preheating
    h_an_remain = h_an_exh - Q_an_needed
    T_anode_exhaust_final = T_anode_out
    while True:
        h_H2f  = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'H2')  * m_H2_out_stack
        h_H2Of = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'H2O') * m_H2O_out_stack
        h_N2f  = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'N2')  * m_N2_out_an_stack
        h_tot  = h_H2f + h_H2Of + h_N2f
        if h_tot <= h_an_remain:
            break
        T_anode_exhaust_final -= 1.0  # 每次降 1 K

    # 氨裂解器入口温度，阳极入口温度，阳极出口温度，阳极最终排气温度，阴极入口温度，阴极出口温度，阴极最终排气温度
    P_total = P_stack - P_NH3_pump - P_H2_pump - P_blower
    Efficiency = P_total / m / 18600000
    if T_anode_exhaust_final < T_crack_in:
        P_total = 0 # 阳极热电耦合失效
        Efficiency = 0
    if T_cathode_exhaust_final < 298.15:
        P_total = 1 # 阴极热电耦合失效
        Efficiency = 1
    if min(T_anode_out, T_cathode_out) < 1023.15:
        P_total = 2 # 电堆热耦合失效
        Efficiency = 2
    params = {
        'P_total': P_total,
        'Efficiency': Efficiency,
        'T_crack_in': T_crack_in,
        'T_anode_out': T_anode_out,
        'T_anode_exhaust_final': T_anode_exhaust_final,
        'T_cathode_out': T_cathode_out,
        'T_cathode_exhaust_final': T_cathode_exhaust_final,
        'm_NH3_in_crack': m_NH3_in_crack,
        'm_H2_in_crack': m_H2_in_crack,
        'm_H2_in_stack': m_H2_in_stack,
        'm_NH3_in_stack': m_NH3_in_stack,
        'm_N2_in_an_stack': m_N2_in_an_stack,
        'm_O2_in_stack': m_O2_in_stack,
        'm_N2_in_ca_stack': m_N2_in_ca_stack,
        'm_H2_out_stack': m_H2_out_stack,
        'm_N2_out_an_stack': m_N2_out_an_stack,
        'm_H2O_out_stack': m_H2O_out_stack,
        'm_O2_out_stack': m_O2_out_stack,
        'm_N2_out_ca_stack': m_N2_out_ca_stack
    }

    return params

if __name__ == '__main__':


    import os



    # 获取脚本所在目录
    folder = os.path.dirname(os.path.abspath(__file__))
    input_file = os.path.join(folder, 'max_values_DS.xlsx')
    output_file = os.path.join(folder, 'output.xlsx')

    # 读取 Excel
    df = pd.read_excel(input_file)

    # 检查必要列
    required = ['current', 'cr', 'er', 'uf']
    for col in required:
        if col not in df.columns:
            raise KeyError(f"输入表缺少必需列: {col}")

    # 逐行计算并写入新列
    results = []
    for i, row in df.iterrows():
        val = DEA_system(row['current'], row['cr'], row['er'], row['uf'])
        print(val['Efficiency'])

