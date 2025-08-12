from catboost import CatBoostRegressor
import numpy as np
import pandas as pd
from Energy_model_stack import compute_temperature as ctm



model_path = "catboost_model.cbm"

def burner(m_H2, m_NH3, m_H2O, m_O2, m_N2, T_in_burner,Area_burner):
    M = np.array([
        2.016e-3,    # H2
        17.031e-3,   # NH3
        18.015e-3,   # H2O
        31.999e-3,   # O2
        28.0134e-3   # N2
    ])
    m = np.array([m_H2, m_NH3, m_H2O, m_O2, m_N2]) + 1E-15

    n = m / M
    X = n / np.sum(n)

    X_test = np.concatenate([
        X,
        [T_in_burner, sum(m) / Area_burner]
    ]).reshape(1, -1)

    X_test = np.log(X_test) / np.log(10)

    model = CatBoostRegressor()
    model.load_model(model_path, format="cbm")

    preds = model.predict(X_test)


    return (10 ** preds)[0]


if __name__ == "__main__":



    m = 1.1e-4
    current = [1000, 2000, 3000, 4000]  # 电流密度

    area_burner = [0.1]  # 后燃室流通截面积

    er = [0.4, 0.8]  # 当量比
    rr = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]  # 再循环率
    dat = pd.DataFrame()
    for i in range(len(current)):
        for j in range(len(er)):

            NO = []
            NO2 = []
            N2O = []

            for k in range(len(rr)):

                try:
                    print(i, j, k,'√')
                    uf = (1 - rr[k]) / (3 * m * 96485 / 0.017 / current[i] / 0.01 / 30 - rr[k])

                    m_H2 = 3 * m * (1 - rr[k]) * (1 - uf) / 17 / (1 - rr[k] * (1 - uf))
                    m_N2 = 14 * m * (1 - rr[k]) / 17 + 79.44 * m / 17 / er[j] / (1 - rr[k] * (1 - uf))
                    m_O2 = 24 * m * (1 - er[j] * uf) / 17 / er[j] / (1 - rr[k] * (1 - uf))
                    m_H2O = 17 * uf * m * (1 - rr[k]) / 17 / er[j] / (1 - rr[k] * (1 - uf))
                    m_NH3 = 0
                    T_a, T_c = ctm(current[i],m,1,uf,er[j],rr[k])
                    a = burner(m_H2, m_NH3, m_H2O, m_O2, m_N2, (T_a + T_c) / 2,area_burner[0])
                    NO.append(a[3] * (m_H2 + m_NH3 + m_H2O + m_O2 + m_N2))
                    NO2.append(a[4] * (m_H2 + m_NH3 + m_H2O + m_O2 + m_N2))
                    N2O.append(a[2] * (m_H2 + m_NH3 + m_H2O + m_O2 + m_N2))
                except:
                    print(i,j,k,'×')
                    NO.append(0)
                    NO2.append(0)
                    N2O.append(0)
            dat['no'] = NO
            dat['n2o'] = N2O
            dat['no2'] = NO2
            dat.to_excel(str(current[i])+'-'+str(er[j])+'.xlsx')


