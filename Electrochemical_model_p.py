import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

'''单电池片的质量与电化学模型'''

class SOFC_electro:
	def __init__(self, 
				 T,
				 # 燃料侧输入流量
				 m_H2_in,      # 阳极氢气输入流量 (kg/s)
				 m_NH3_in,     # 阳极氨气输入流量 (kg/s)
				 m_N2_in_an,   # 阳极氮气输入流量 (kg/s)
				 m_H2O_in,     # 阳极水输入流量 (kg/s)
				 # 空气测输入流量
				 m_O2_in,      # 阴极氧气输入流量 (kg/s)
				 m_N2_in_ca,   # 阴极氮气输入流量 (kg/s)
				 current,
				 # aa,
				 # bb,
				 # cc,
				 # dd,
				 # ee,
				 # gg,
				 # hh,
				 # ii,
				 # jj,
				 # kk,
				 # ll,
				 # mm,
				 # hhe,
				 # iie,
				 # jje,
				 # kke
				 ):
		"""
		初始化 SOFC 参数，所有参数均由调用时传入。
		"""
		par=[6.35453812e+04, 3.23857145e+19, 2.04899800e-01, 9.20586289e+04, 9.27030052e+19, 4.22394301e-03, 1.85319133e+19, 5.34981689e+19, 5.94046968e+16, 7.40115262e+18, 9.82584895e+02, 9.67381901e+02, 2.58424457e+05, 1.47969700e+05, 3.33869380e+05, 2.38909283e+05]
		aa = par[0]
		bb = par[1]
		cc = par[2]
		dd = par[3]
		ee = par[4]
		gg = par[5]
		hh = par[6]
		ii = par[7]
		jj = par[8]
		kk = par[9]
		ll = par[10]
		mm = par[11]
		hhe = par[12]
		iie = par[13]
		jje = par[14]
		kke = par[15]
		self.T = T
		#阳极总压
		P_anode = 1      # 阳极压力 (bar)
		P_cathode = 1    # 阴极压力 (bar)
		#电池片结构参数
		L_anode = 450E-6      # 阳极厚度 (m)
		L_cathode = 20E-6    # 阴极厚度 (m)
		L_elec = 10E-6       # 电解质厚度 (m)
		L_inter = 1E-3      # 连接层厚度 (m)
		porosity_an = 0.3    # 阳极孔隙率
		tortuosity_an = 6   # 阳极弯曲度
		porosity_ca = 0.3  # 阴极孔隙率
		tortuosity_ca =  6  # 阴极弯曲度
		number_cell = 30  # 电池片个数
		Area_cell = 0.01
		# 燃料侧输入计算
		n_H2_in = m_H2_in / 0.002
		n_N2_in_an = m_N2_in_an / 0.028
		n_NH3_in = m_NH3_in / 0.017
		n_H2O_in = m_H2O_in / 0.018
		n_total_in_an = n_H2_in + n_N2_in_an + n_NH3_in + n_H2O_in
		self.P_H2_in = n_H2_in / n_total_in_an
		self.P_NH3_in = n_NH3_in / n_total_in_an
		self.P_N2_in_an = n_N2_in_an / n_total_in_an
		self.P_H2O_in = n_H2O_in / n_total_in_an
		self.n_H2_in = n_H2_in
		self.n_N2_in_an = n_N2_in_an
		self.n_H2O_in = n_H2O_in
		self.n_NH3_in = n_NH3_in
		self.P_an = P_anode
		
		# 阴极侧气体输入计算
		n_O2_in = m_O2_in / 0.032
		n_N2_in_ca = m_N2_in_ca / 0.028
		self.P_O2_in = n_O2_in / (n_O2_in + n_N2_in_ca)
		self.P_N2_in_ca = n_N2_in_ca / (n_O2_in + n_N2_in_ca)
		self.n_O2_in = n_O2_in
		self.n_N2_in_ca = n_N2_in_ca
		self.P_ca = P_cathode

		# 电池片结构参数
		self.L_elec = L_elec
		self.L_anode = L_anode
		self.L_cathode = L_cathode
		self.L_inter = L_inter
		self.porosity_an = porosity_an
		self.tortuosity_an = tortuosity_an
		self.porosity_ca = porosity_ca
		self.tortuosity_ca = tortuosity_ca
		self.number_cell = number_cell
		self.i = current
		self.S = Area_cell
		self.aa = aa
		self.bb = bb
		self.cc = cc
		self.dd = dd
		self.ee = ee
		self.gg = gg
		self.hh = hh
		self.ii = ii
		self.jj = jj
		self.kk = kk
		self.ll = ll
		self.mm = mm
		self.hhe = hhe
		self.iie = iie
		self.jje = jje
		self.kke = kke
	'''电池片的质量守恒'''
	def fuel_utilization(self):
		'''后续可导入氨裂解动力学公式并修改代码 (* 1)'''
		n_H2_in_total = self.n_H2_in + self.n_NH3_in * 1.5 * 1
		return self.i * self.S / 2 / 96485 / n_H2_in_total * self.number_cell
	def n_H2_out(self):
		'''后续可导入氨裂解动力学公式并修改代码 (* 1)'''
		n_H2_in_total = self.n_H2_in + self.n_NH3_in * 1.5 * 1
		return n_H2_in_total * (1 - self.fuel_utilization())
	def n_H2O_out(self):
		'''后续可导入氨裂解动力学公式并修改代码 (* 1)'''
		n_H2_in_total = self.n_H2_in + self.n_NH3_in * 1.5 * 1
		return self.n_H2O_in + n_H2_in_total * self.fuel_utilization()
	def n_N2_out_an(self):
		'''后续可导入氨裂解动力学公式并修改代码 (* 1)'''
		return self.n_N2_in_an + self.n_NH3_in * 0.5 * 1
	def n_NH3_out(self):
		'''后续可导入氨裂解动力学公式并修改代码 (* 1)'''
		return self.n_NH3_in * (1 - 1)
	def n_O2_out(self):
		n_H2_in_total = self.n_H2_in + self.n_NH3_in * 1.5
		n_O2_consumption = n_H2_in_total * self.fuel_utilization() / 2
		return self.n_O2_in - n_O2_consumption
	def n_N2_out_ca(self):
		return self.n_N2_in_ca
	def P_H2_out(self):
		n_total_out_an = self.n_H2_out() + self.n_H2O_out() + self.n_NH3_out() + self.n_N2_out_an()
		return self.n_H2_out() / n_total_out_an
	def P_N2_out_an(self):
		n_total_out_an = self.n_H2_out() + self.n_H2O_out() + self.n_NH3_out() + self.n_N2_out_an()
		return self.n_N2_out_an() / n_total_out_an
	def P_H2O_out(self):
		n_total_out_an = self.n_H2_out() + self.n_H2O_out() + self.n_NH3_out() + self.n_N2_out_an()
		return self.n_H2O_out() / n_total_out_an
	def P_NH3_out(self):
		n_total_out_an = self.n_H2_out() + self.n_H2O_out() + self.n_NH3_out() + self.n_N2_out_an()
		return self.n_NH3_out() / n_total_out_an
	def P_O2_out(self):
		n_total_out_ca = self.n_O2_out() + self.n_N2_out_ca()
		return self.n_H2_out() / n_total_out_ca
	def P_N2_out_ca(self):
		n_total_out_ca = self.n_O2_out() + self.n_N2_out_ca()
		return self.n_N2_out_ca() / n_total_out_ca
	
	'''电池片的热力学模型'''
	def reversible_voltage(self):
		'''H2-O2电化学反应的标准电势，取自书籍《Fuel Cell Fundamentals》'''
		return 1.27222 - 2.86985E-4 * self.T
	def Nernst_voltage(self):
		a_H2 = self.P_H2_out()
		a_H2O = self.P_H2O_out()
		a_O2 = self.P_O2_out()
		a = np.log((a_H2O + 1E-4) / (a_H2 * a_O2 ** 0.5))
		return self.reversible_voltage() - 8.314 * self.T / 2 / 96485 * a
	
	def Diffusion_an(self):
		'''
		Fuller扩散方程，取自《The Properties of Gases & Liquids》
		'''
		M_H2_N2 = 2 / (1 / 0.028 + 1 / 0.002) * 1000
		M_H2_H2O = 2 / (1 / 0.018 + 1 / 0.002) * 1000
		M_N2_H2O = 2 / (1 / 0.018 + 1 / 0.028) * 1000
		M_N2_NH3 = 2 / (1 / 0.017 + 1 / 0.028) * 1000
		M_H2_NH3 = 2 / (1 / 0.017 + 1 / 0.002) * 1000
		M_H2O_NH3 = 2 / (1 / 0.017 + 1 / 0.018) * 1000
		
		S_H2_N2 = (6.12 ** (1 / 3) + 18.5 ** (1 / 3)) ** 2
		S_H2_NH3 = (6.12 ** (1 / 3) + 20.7 ** (1 / 3)) ** 2
		S_H2_H2O = (6.12 ** (1 / 3) + 13.1 ** (1 / 3)) ** 2
		S_N2_NH3 = (18.5 ** (1 / 3) + 20.7 ** (1 / 3)) ** 2
		S_N2_H2O = (18.5 ** (1 / 3) + 13.1 ** (1 / 3)) ** 2
		S_NH3_H2O = (20.7 ** (1 / 3) + 13.1 ** (1 / 3)) ** 2
		
		D_H2_N2 = 0.00143 * self.T ** 1.75 / self.P_an / M_H2_N2 ** 0.5 / S_H2_N2
		D_H2_NH3 = 0.00143 * self.T ** 1.75 / self.P_an / M_H2_NH3 ** 0.5 / S_H2_NH3
		D_H2_H2O = 0.00143 * self.T ** 1.75 / self.P_an / M_H2_H2O ** 0.5 / S_H2_H2O
		D_N2_NH3 = 0.00143 * self.T ** 1.75 / self.P_an / M_N2_NH3 ** 0.5 / S_N2_NH3
		D_N2_H2O = 0.00143 * self.T ** 1.75 / self.P_an / M_N2_H2O ** 0.5 / S_N2_H2O
		D_NH3_H2O = 0.00143 * self.T ** 1.75 / self.P_an / M_H2O_NH3 ** 0.5 / S_NH3_H2O
		X_H2 = self.P_H2_out() / D_H2_N2 + self.P_H2_out() / D_H2_NH3 + self.P_H2_out() / D_H2_H2O
		X_N2 = self.P_N2_out_an() / D_N2_NH3 + self.P_N2_out_an() / D_N2_H2O + self.P_N2_out_an() / D_H2_N2
		X_H2O = self.P_H2O_out() / D_H2_H2O + self.P_H2O_out() / D_N2_H2O + self.P_H2O_out() / D_NH3_H2O
		X_NH3 = self.P_NH3_out() / D_H2_NH3 + self.P_NH3_out() / D_N2_NH3 + self.P_NH3_out() / D_NH3_H2O
		return (X_H2 + X_N2 + X_H2O + X_NH3) * self.porosity_an / self.tortuosity_an
	
	def Diffusion_ca(self):
		M_O2_N2 = 2 / (1 / 0.028 + 1 / 0.032) * 1000
		S_O2_N2 = (16.3 ** (1 / 3) + 18.5 ** (1 / 3)) ** 2
		D_O2_N2 = 0.00143 * self.T ** 1.75 / self.P_ca / M_O2_N2 ** 0.5 / S_O2_N2
		return D_O2_N2 * self.porosity_ca / self.tortuosity_ca
	
	def P_H2_TPB(self):
		# ~ print('---------')
		# ~ print(self.Diffusion_an())
		# ~ print(self.Diffusion_ca())
		# ~ print('---------')
		return self.P_H2_out() - 8.314 * self.S * self.i * self.T * self.L_anode / 2 / 96485 / self.Diffusion_an()
	def P_O2_TPB(self):
		return self.P_O2_out() - 8.314 * self.S * self.i * self.T * self.L_cathode / 4 / 96485 / self.Diffusion_ca()

	'''电化学动力学——电化学极化'''
	def activation_polarization_an(self):
		activity_energy_an = self.aa # J
		factor_pre_exponential_an = self.bb
		factor_conc_exponential_an = self.cc
		ap_conc_an = 2 * 96485 * self.P_H2_TPB() ** factor_conc_exponential_an
		ap_activ_an = factor_pre_exponential_an * np.exp(-activity_energy_an / 8.314 / self.T)
		i_exchange_an = ap_conc_an * ap_activ_an / 8.314 / self.T
		return 8.314 * self.T / 2 / 96485 * np.arcsinh(self.i / i_exchange_an)
		
	def activation_polarization_ca(self):
		activity_energy_ca = self.dd # J
		factor_pre_exponential_ca = self.ee
		factor_conc_exponential_ca = self.gg
		ap_conc_ca = 2 * 96485 * self.P_O2_TPB() ** factor_conc_exponential_ca
		ap_activ_ca = factor_pre_exponential_ca * np.exp(-activity_energy_ca / 8.314 / self.T)
		i_exchange_ca = ap_conc_ca * ap_activ_ca / 8.314 / self.T
		return 8.314 * self.T / 4 / 96485 * np.arcsinh(self.i / i_exchange_ca)
	
	'''传质动力学——浓度极化(可能存在正负号的问题)'''
	def concentration_polarization_an(self):
		i_limit_an = self.ll * 96485 * (self.P_H2_in + self.P_H2_out()) * self.Diffusion_an() / self.L_anode / 8.314 / self.T
		return 8.314 * self.T / 2 / 96485 * np.log(i_limit_an / (i_limit_an - self.i))
	def concentration_polarization_ca(self):
		i_limit_ca = self.mm * 2 * 96485 * (self.P_O2_in + self.P_O2_out()) * self.Diffusion_ca() / self.L_anode / 8.314 / self.T
		return 8.314 * self.T / 4 / 96485 * np.log(i_limit_ca / (i_limit_ca - self.i))
	
	'''电荷输运动力学——电池片欧姆极化'''
	def ohmic_polarization(self):
		conductivity_an = self.hh * np.exp(-self.hhe / 8.314 / self.T)
		conductivity_ca = self.ii * np.exp(-self.iie / 8.314 / self.T)
		conductivity_ele = self.jj * np.exp(-self.jje / 8.314 / self.T)

		ohmic_anode = self.L_anode / conductivity_an
		ohmic_cathode = self.L_cathode / conductivity_ca
		ohmic_ele = self.L_elec / conductivity_ele
		
		return self.i * (ohmic_anode + ohmic_cathode + ohmic_ele)
	
	'''实际电压'''
	def actual_voltage(self):
		conductivity_inter = self.kk * np.exp(-self.kke / 8.314 / self.T)
		NC = self.number_cell
		ohmic_inter = self.L_inter / conductivity_inter
		Nernst = self.Nernst_voltage()
		Acti_ca = self.activation_polarization_ca()
		Acti_an = self.activation_polarization_an()
		Conc_ca = self.concentration_polarization_ca()
		Conc_an = self.concentration_polarization_an()
		Ohm_cell = self.ohmic_polarization()
		actual_voltage_one_cell = Nernst - Acti_ca - Acti_an - Conc_ca - Conc_an - Ohm_cell
		
		return actual_voltage_one_cell * NC - self.i * (NC + 1) * ohmic_inter
	


if __name__ == "__main__":
	T = 1023.15
	# 燃料侧输入流量
	m_H2_in = 2.28972E-5      # 阳极氢气输入流量 (kg/s)
	m_H2_in2 = 2.28972E-5 / 15 * 9      # 阳极氢气输入流量 (kg/s)
	m_NH3_in = 0     # 阳极氨气输入流量 (kg/s)
	m_N2_in_an = 0   # 阳极氮气输入流量 (kg/s)
	m_N2_in_an2 = 6.3708E-5   # 阳极氮气输入流量 (kg/s)
	m_H2O_in = 0     # 阳极水输入流量 (kg/s)
	# 空气测输入流量
	m_O2_in = 2.2921E-4      # 阴极氧气输入流量 (kg/s)
	m_N2_in_ca = 7.5877E-4   # 阴极氮气输入流量 (kg/s)

	current = np.array([2500,2600,2800,2900,3000]) #2778      # 电流密度 (A/m²)

	a = SOFC_electro(T, m_H2_in, m_NH3_in, m_N2_in_an, m_H2O_in,\
	m_O2_in, m_N2_in_ca, current)

	a2 = SOFC_electro(T, m_H2_in2, m_NH3_in, m_N2_in_an2, m_H2O_in,\
	m_O2_in, m_N2_in_ca, current)
	voltage_test = [35.32, 31.48, 30.09, 29.04, 28.13, 27.359, 26.55, 25.81, 25.07]
	voltage_test2 = [26.06,25.85,25.41,25.17,24.91]
	i_test = np.linspace(0,4000,9)
	i_test2 = np.array([2500,2600,2800,2900,3000])
	plt.plot(i_test,voltage_test,'*')
	plt.plot(current,a.actual_voltage())
	plt.show()
	ax0 = pd.DataFrame()
	ax1 = pd.DataFrame()
	ax0[0] = current
	ax0[1] = a.actual_voltage()
	ax1[0] = current
	ax1[1] = a2.actual_voltage()
	#ax0.to_excel('000wc.xlsx')
	ax1.to_excel('111wc.xlsx')
