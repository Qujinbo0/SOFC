from Energy_model_stack import compute_temperature as ctm
from Electrochemical_model_p import SOFC_electro as sel
from burner import burner
from CoolProp.CoolProp import PropsSI
import pandas as pd
import numpy as np
import os


def NDEAR_system(current, er, cr, uf, rr):
    area = 0.01  # m2

    m = (0.017 * current * 0.01 * 30) / (3 * 96485 * uf) * (1 - rr * (1 - uf))
    '''电堆出入口的组分'''
    m_NH3_in_stack = m * (1 - cr)  # 阳极氨气输入流量 (kg/s)
    m_H2_in_stack = m * 3 / 17 * (cr + rr * (1 - uf) * (1 - cr)) / (1 - rr * (1 - uf))  # 阳极氢气输入流量 (kg/s)
    m_N2_in_an_stack = m * 14 / 17 * cr  # 阳极氮气输入流量 (kg/s)
    m_H2O_in_stack = 0  # 阳极水输入流量 (kg/s)
    # 空气测输入流量
    m_O2_in_stack = m * 23.99808 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氧气输入流量 (kg/s)
    m_N2_in_ca_stack = m * 79.44192 / 17 / (er * (1 - rr * (1 - uf)))  # 阴极氮气输入流量 (kg/s)


    '''重整器入口的组分'''
    m_NH3_in_crack = m
    m_H2_in_crack = m * 3 * (1 - uf) / 17 / (1 - rr * (1 - uf)) * rr

    '''燃烧器入口组分'''
    m_H2_in_burner = 3 * m * (1 - rr) * (1 - uf) / 17 / (1 - rr * (1 - uf))
    m_N2_in_burner = 14 * m * (1 - rr) / 17 + 79.44192 * m / 17 / (er * (1 - rr * (1 - uf)))
    m_O2_in_burner = 23.99808 * m * (1 - er * uf) / 17 / (er * (1 - rr * (1 - uf)))
    m_H2O_in_burner = 27 * uf * m / 17 * (1 - rr) / (1 - rr * (1 - uf))

    '''燃烧器出口组分'''

    m_N2_out_burner = 14 * m / 17 + 79.44192 * m / 17 / (er * (1 - rr * (1 - uf)))
    m_O2_out_burner = 23.99808 * m / 17 * (1 / (er * (1 - rr * (1 - uf))) - 1)
    m_H2O_out_burner = 27 * m / 17 * (1 - rr) / (1 - rr * (1 - uf))

    '''再循环组分'''
    m_H2_rec = 3 * m * rr * (1 - uf) / 17 / (1 - rr * (1 - uf))
    m_N2_rec = 14 * m * rr / 17
    m_H2O_rec = 27 * uf * m / 17 * rr / (1 - rr * (1 - uf))

    # 计算BoP耗功
    '''膜分离泵功率（假设一个比例系数,压比为4）'''
    T_pump_in, P1, P2, n_H2_pump = 99 + 273.15, 1e5, 1e5 * 4, 0.7

    P_H2_pump = (m_H2_rec * ((PropsSI('H', 'S', PropsSI('S', 'T', T_pump_in, 'P', P1, 'H2'), 'P', P2, 'H2')
                                    - PropsSI('H', 'T', T_pump_in, 'P', P1, 'H2')) / n_H2_pump)
                 + m_N2_rec * ((PropsSI('H', 'S', PropsSI('S', 'T', T_pump_in, 'P', P1, 'N2'), 'P', P2, 'N2')
                                         - PropsSI('H', 'T', T_pump_in, 'P', P1, 'N2')) / n_H2_pump))

    m_H2 = m_H2_rec
    m_N2 = m_N2_rec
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
    coefficient_blower = 3E4  # W/(kg/s)
    P_blower = coefficient_blower * (m_O2_in_stack + m_N2_in_ca_stack)

    '''氨燃料泵功率（假设一个比例系数,常压液氨，压差在12-16bar，效率在0.6-0.7）'''
    coefficient_ammonia_pump = 2E3  # W/(kg/s)
    P_NH3_pump = coefficient_ammonia_pump * m

    # 计算电堆输出功
    voltage = sel(1023.15, m_H2_in_stack, m_NH3_in_stack, m_N2_in_an_stack, m_H2O_in_stack, m_O2_in_stack, m_N2_in_ca_stack,
                  current)
    P_stack = voltage.actual_voltage() * current * area

    '''热电耦合计算'''

    # 电堆和后燃室排气温度
    T_anode_out, T_cathode_out = ctm(current,m,cr,uf,er,rr)

    Burner_output = burner(m_H2_in_burner, 0, m_H2O_in_burner, m_O2_in_burner, m_N2_in_burner, (T_anode_out + T_cathode_out) / 2, 0.1)
    T_burner_out = Burner_output[-1]
    m_NOx = (Burner_output[3] + Burner_output[4]) * (m_H2_in_burner + m_N2_in_burner + m_O2_in_burner + m_H2O_in_burner)
    m_N2O = (Burner_output[2]) * (m_H2_in_burner + m_N2_in_burner + m_O2_in_burner + m_H2O_in_burner)


    # 阴极热循环自维持 （设定）少了氧气、多了水和氮气的混合物比热容要大
    # 假设空气预热器低温口温差在10℃
    h_O2_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'O2') * m_O2_in_stack
    h_N2_in_ca_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'N2') * m_N2_in_ca_stack
    h_O2_in_preheater = PropsSI('H', 'T', 298.15, 'P', 101325, 'O2') * m_O2_in_stack
    h_N2_in_ca_preheater = PropsSI('H', 'T', 298.15, 'P', 101325, 'N2') * m_N2_in_ca_stack
    heat_for_cathode_preheating = h_O2_in_stack + h_N2_in_ca_stack - h_O2_in_preheater - h_N2_in_ca_preheater
    T_cathode_exhaust_final = 308.15
    h_H2O_burner_out = PropsSI('H', 'T', T_burner_out, 'P', 101325, 'H2O')
    h_O2_burner_out = PropsSI('H', 'T', T_burner_out, 'P', 101325, 'O2')
    h_N2_burner_out = PropsSI('H', 'T', T_burner_out, 'P', 101325, 'N2')

    h_burner_out = h_H2O_burner_out * m_H2O_out_burner + h_N2_burner_out * m_N2_out_burner + h_O2_burner_out * m_O2_out_burner

    # 阴极最终排气焓
    h_H2O_cathode_out = PropsSI('H', 'T', T_cathode_exhaust_final, 'P', 101325, 'H2O')
    h_O2_cathode_out = PropsSI('H', 'T', T_cathode_exhaust_final, 'P', 101325, 'O2')
    h_N2_cathode_out = PropsSI('H', 'T', T_cathode_exhaust_final, 'P', 101325, 'N2')
    h_cathode_out = h_H2O_cathode_out * m_H2O_out_burner + h_N2_cathode_out * m_N2_out_burner + h_O2_cathode_out * m_O2_out_burner
    # 给阴极的流量占后燃室总排气流量的比值x
    x = heat_for_cathode_preheating / (h_burner_out - h_cathode_out)


    # 氨裂解器入口温度

    h_H2_in_crack_init = PropsSI('H', 'T', T_pump_out, 'P', 101325, 'H2') * m_H2_in_crack
    h_NH3_in_crack_init = PropsSI('H', 'T', 298.15, 'P', 101325, 'NH3') * m_NH3_in_crack
    T_crack_in = 298.15
    h_crack_in = 0
    while (h_H2_in_crack_init + h_NH3_in_crack_init) > h_crack_in:
        T_crack_in += 1
        h_H2_in_crack = PropsSI('H', 'T', T_crack_in, 'P', 101325, 'H2') * m_H2_in_crack
        h_NH3_in_crack = PropsSI('H', 'T', T_crack_in, 'P', 101325, 'NH3') * m_NH3_in_crack
        h_crack_in = h_H2_in_crack + h_NH3_in_crack

    # 再循环废气的热量
    h_rec_high = (m_H2_rec * PropsSI('H', 'T', T_anode_out, 'P', 101325, 'H2')
                  + m_N2_rec * PropsSI('H', 'T', T_anode_out, 'P', 101325, 'N2')
                  + m_H2O_rec * PropsSI('H', 'T', T_anode_out, 'P', 101325, 'H2O'))
    h_rec_low = (m_H2_rec * PropsSI('H', 'T', T_crack_in + 10, 'P', 101325, 'H2')
                  + m_N2_rec * PropsSI('H', 'T', T_crack_in + 10, 'P', 101325, 'N2')
                  + m_H2O_rec * PropsSI('H', 'T', T_crack_in + 10, 'P', 101325, 'H2O'))
    h_rec = h_rec_high - h_rec_low

    # 氨/氢预热+裂解所需能量
    heat_for_crack = 2.71E6 * cr * m
    h_H2_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'H2') * m_H2_in_stack
    h_NH3_in_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'NH3') * m_NH3_in_stack
    h_N2_in_an_stack = PropsSI('H', 'T', 1023.15, 'P', 101325, 'N2') * m_N2_in_an_stack
    heat_for_anode_preheating = h_N2_in_an_stack + h_NH3_in_stack + h_H2_in_stack - h_H2_in_crack - h_NH3_in_crack
    Q_an_needed = heat_for_crack + heat_for_anode_preheating

    # 再循环系统中的能量匹配
    # 氨氢混合气进入再循环系统的质量分数y

    y = h_rec / Q_an_needed
    if y > 1:
        y = 1

    # 再循环系统外部的氨/氢主预热系统热匹配
    # 计算阳极最终排气温度

    m_N2_anode_final = m_N2_out_burner * (1 - x)
    m_H2O_anode_final = m_H2O_out_burner * (1 - x)
    m_O2_anode_final = m_O2_out_burner * (1 - x)

    h_burner_out_for_anode = h_burner_out * (1 - x)

    T_anode_exhaust_final = T_burner_out
    while True:
        h_H2Of = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'H2O') * m_H2O_anode_final
        h_N2f = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'N2') * m_N2_anode_final
        h_O2f = PropsSI('H', 'T', T_anode_exhaust_final, 'P', 101325, 'O2') * m_O2_anode_final
        h_tot = h_O2f + h_H2Of + h_N2f
        if (h_burner_out_for_anode - h_tot) > Q_an_needed * (1 - y):
            break
        T_anode_exhaust_final -= 1.0  # 每次降 1 K
    Temperature = [T_crack_in, 1023.15, T_anode_out, T_anode_exhaust_final, 1023.15, T_cathode_out,
                   T_cathode_exhaust_final, T_burner_out]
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
        'T_burner_out': T_burner_out,
        'm_NH3_in_crack': m_NH3_in_crack,
        'm_H2_in_crack': m_H2_in_crack,
        'm_H2_in_stack': m_H2_in_stack,
        'm_NH3_in_stack': m_NH3_in_stack,
        'm_N2_in_an_stack': m_N2_in_an_stack,
        'm_O2_in_stack': m_O2_in_stack,
        'm_N2_in_ca_stack': m_N2_in_ca_stack,
        'm_H2_out_stack': m_H2_rec,
        'm_N2_out_an_stack': m_N2_rec,
        'm_H2O_out_stack': m_H2O_rec,
        'm_H2_in_burner': m_H2_in_burner,
        'm_N2_in_burner': m_N2_in_burner,
        'm_O2_in_burner': m_O2_in_burner,
        'm_H2O_in_burner': m_H2O_in_burner,
        'm_N2_out_burner': m_N2_out_burner,
        'm_O2_out_burner': m_O2_out_burner,
        'm_H2O_out_burner': m_H2O_out_burner,
        'x': x,
        'y': y,
        'm_NOx': m_NOx,
        'm_N2O': m_N2O
    }
    return params



if __name__ == '__main__':
    folder = os.path.dirname(os.path.abspath(__file__))
    input_file = os.path.join(folder, '_____________________4000_______________.xlsx')

    # 读取 Excel
    df = pd.read_excel(input_file)

    # 检查必要列
    required = ['current', 'cr', 'er', 'uf', 'rr']
    for col in required:
        if col not in df.columns:
            raise KeyError(f"输入表缺少必需列: {col}")

    # 逐行计算并写入新列
    results = []
    for i, row in df.iterrows():
        result = NDEAR_system(row['current'], row['er'], row['cr'], row['uf'], row['rr'])
        print(result['m_NOx'],result['m_N2O'])