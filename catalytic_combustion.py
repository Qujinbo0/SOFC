import numpy as np
import matplotlib.pyplot as plt
import cantera as ct

def cata_combustion(T,mdot,O2,N2,H2,NH3,H2O):
    try:
        p = ct.one_atm  # pressure
        tinlet = T  # inlet temperature
        tsurf = tinlet  # surface temperature
        mdot = mdot  # kg/m^2/s
        transport = 'mixture-averaged'  # transport model
        comp1 = 'O2:{}, N2:{}, H2:{}, NH3:{}, H2O:{}'.format(O2,N2,H2,NH3,H2O)
        width = 0.1  # m
        loglevel = 0  # amount of diagnostic output (0 to 5)
        surf_phase = ct.Interface("NH3_H2_catalytic.yaml", "Pt_surf")
        surf_phase.TP = tsurf, p
        gas = surf_phase.adjacent["gas"]
        gas.TPX = tinlet, p, comp1
        sim = ct.ImpingingJet(gas=gas, width=width, surface=surf_phase)
        sim.inlet.mdot = mdot
        sim.inlet.T = tinlet
        sim.inlet.X = comp1
        sim.surface.T = tsurf
        sim.surface.coverage_enabled = True
        for mult in np.logspace(-5, 0, 6):
            surf_phase.set_multiplier(mult)
            gas.set_multiplier(mult)
            #print('Multiplier =', mult)
            sim.solve(loglevel)
        # sim.show()
        fig, ax = plt.subplots()
        major = ('O2', 'H2', 'H2O','NH3','NO','NO2','N2O','N2')
        states = sim.to_array()
        # ax.plot(states.grid, states(*major).X, label=major)
        # ax.set(xlabel='distance from inlet [m]', ylabel='mole fractions')
        # ax.legend()
        # plt.show()

        return [max(sim.T), states(*major).Y.T[0][-1],states(*major).Y.T[1][-1],states(*major).Y.T[2][-1],
                states(*major).Y.T[3][-1],states(*major).Y.T[4][-1],states(*major).Y.T[5][-1],
                states(*major).Y.T[6][-1],states(*major).Y.T[7][-1]]
    except:
        return [0,0,0,0,0,0,0,0,0]

if __name__ == "__main__":

    # print(cata_combustion(900,0.06,1,1,1,1,1))
    import numpy as np
    import pandas as pd

    m = 1.1e-4
    current = [1000,2000,3000] # 电流密度
    
    area_burner = [0.001,0.01,0.1] # 后燃室流通截面积

    er = [0.4,0.8] # 当量比
    rr = [0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9] # 再循环率
    uf = (1 - rr) / (3 * m * 96485 / 0.017 / current / 0.01 / 30 - rr)
    
    
    
    
    m_H2 = 3 * m * (1 - rr) * (1 - uf) / 17 / (1 - rr * (1 - uf))
    m_N2 = 14 * m * (1 - rr) / 17 + 79.44 * m / 17 / er / (1 - rr * (1 - uf))
    m_O2 = 24 * m * (1 - er * uf) / 17 / er / (1 - rr * (1 - uf))
    m_H2O = 17 * uf * m * (1 - rr) / 17 / er / (1 - rr * (1 - uf))
    m_NH3 = 0
    
    M_H2  = 2.016    # H₂
    M_H2O = 18.015   # H₂O
    M_O2  = 32.00    # O₂
    M_N2  = 28.014   # N₂
    M_NH3 = 17.031   # NH₃

    # 计算各物质摩尔数
    n_H2  = m_H2  / M_H2
    n_H2O = m_H2O / M_H2O
    n_O2  = m_O2  / M_O2
    n_N2  = m_N2  / M_N2
    n_NH3 = m_NH3 / M_NH3

    # 总摩尔数
    n_total = n_H2 + n_H2O + n_O2 + n_N2 + n_NH3

    # 计算摩尔比例
    x_H2  = n_H2  / n_total
    x_H2O = n_H2O / n_total
    x_O2  = n_O2  / n_total
    x_N2  = n_N2  / n_total
    x_NH3 = n_NH3 / n_total

    tem = [1100,1150,1200,1250,1300]
    m_total = (m_H2 + m_H2O + m_O2 + m_N2) / area_burner

    for m in mass_list:
        for T in tem:
            data_save = pd.DataFrame()
            for i in range(400):
                print(m,T,i)
                c1, c2, c3, c4, c5 = comp_df[i]
                print(c1, c2, c3, c4, c5)
                out = cata_combustion(T, m, c1, c2, c3, c4, c5)
                print(out)
                data_save[i] = out
            data_save.to_excel(str(m)+'+'+str(T)+'.xlsx')

