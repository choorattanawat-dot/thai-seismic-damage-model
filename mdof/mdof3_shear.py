"""MDOF ขั้น 2-4: shear building 3 ชั้น  (หน่วย kN, m, s ; มวล = ตัน)
ขั้น 2  eigen: สูตรปิด (มือ) vs numpy vs OpenSeesPy
ขั้น 3  response spectrum: SRSS vs CQC
ขั้น 4  SDOF เทียบเท่าของโหมด 1 (ใช้กับ pushover / fragility)
รัน:  python mdof3_shear.py
"""
import numpy as np
import openseespy.opensees as ops

N, m, k = 3, 100.0, 40000.0          # ชั้น, ตัน/ชั้น, kN/m ต่อชั้น
g, zeta = 9.81, 0.05
Sa_max, Tc = 0.6, 0.5                # สเปกตรัมอย่างง่าย (g, s)
Sa = lambda T: (Sa_max if T <= Tc else Sa_max * Tc / T) * g

# ---------- ขั้น 2 ----------
# (ก) มือ: สูตรปิดของ shear building ชั้นเท่ากัน  w_n = 2*sqrt(k/m)*sin((2n-1)pi/(2(2N+1)))
n = np.arange(1, N + 1)
w_hand = 2 * np.sqrt(k / m) * np.sin((2 * n - 1) * np.pi / (2 * (2 * N + 1)))

# (ข) numpy: (K - w^2 M) phi = 0
M = np.eye(N) * m
K = np.zeros((N, N))
for i in range(N):
    K[i, i] += k
    if i + 1 < N:
        K[i, i] += k; K[i, i + 1] -= k; K[i + 1, i] -= k
w2, V = np.linalg.eigh(K / m)        # M = m*I จึงหารตรงได้
w_np = np.sqrt(w2)
phi = V / V[-1, :]                   # ปรับให้ชั้นบนสุด = 1

# (ค) OpenSeesPy: โมเดล 1 มิติ สปริง zeroLength ต่อระหว่างชั้น
ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(0, 0.0); ops.fix(0, 1)
ops.uniaxialMaterial('Elastic', 1, k)
for i in range(1, N + 1):
    ops.node(i, 0.0); ops.mass(i, m)
    ops.element('zeroLength', i, i - 1, i, '-mat', 1, '-dir', 1)
w_ops = np.sqrt(np.array(ops.eigen('-fullGenLapack', N)))
phi_ops = np.array([[ops.nodeEigenvector(i, j, 1) for j in range(1, N + 1)] for i in range(1, N + 1)])
phi_ops = phi_ops / phi_ops[-1, :]

print('ขั้น 2: คาบ T (s)')
print(' โหมด    มือ      numpy    OpenSees  ต่าง%')
for j in range(N):
    Th, Tn, To = 2 * np.pi / w_hand[j], 2 * np.pi / w_np[j], 2 * np.pi / w_ops[j]
    print(f'  {j+1}    {Th:.4f}   {Tn:.4f}   {To:.4f}   {abs(To-Th)/Th*100:.1e}')
print(' mode shape (แถว = ชั้น 1..3, คอลัมน์ = โหมด) numpy:\n', np.round(phi, 4))
print(' ต่างจาก OpenSees สูงสุด:', f'{np.abs(phi - phi_ops).max():.1e}')

# ---------- ขั้น 3 ----------
iota = np.ones(N)
L = phi.T @ M @ iota
Mn = np.einsum('ij,ij->j', phi, M @ phi)
Gam, Meff = L / Mn, L**2 / Mn
T = 2 * np.pi / w_np
San = np.array([Sa(t) for t in T])
U = phi * Gam * San / w_np**2                 # การเคลื่อนที่สูงสุดรายโหมด (m)
F = M @ phi * Gam * San                       # แรงสถิตเทียบเท่ารายโหมด (kN)
Vst = np.cumsum(F[::-1], axis=0)[::-1]        # แรงเฉือนชั้นรายโหมด
# สัมประสิทธิ์ CQC (Der Kiureghian, zeta เท่ากันทุกโหมด)
b = w_np[None, :] / w_np[:, None]
rho = 8 * zeta**2 * (1 + b) * b**1.5 / ((1 - b**2)**2 + 4 * zeta**2 * b * (1 + b)**2)
srss = lambda R: np.sqrt((R**2).sum(axis=1))
cqc = lambda R: np.sqrt(np.einsum('in,nm,im->i', R, rho, R))

print('\nขั้น 3: modal')
for j in range(N):
    print(f'  โหมด {j+1}: Gamma={Gam[j]:+.4f}  Meff/M={Meff[j]/(N*m):.4f}  Sa={San[j]/g:.3f}g  Vb={Vst[0,j]:+.1f} kN')
print('  ผลรวม Meff/M =', round(Meff.sum() / (N * m), 6))
print('  rho (CQC):\n', np.round(rho, 4))
print('  ชั้น   u_SRSS(mm)  u_CQC(mm)   V_SRSS(kN)  V_CQC(kN)  V_ABS(kN)')
for i in range(N - 1, -1, -1):
    print(f'   {i+1}     {srss(U)[i]*1e3:8.2f}   {cqc(U)[i]*1e3:8.2f}    {srss(Vst)[i]:8.1f}   {cqc(Vst)[i]:8.1f}   {np.abs(Vst[i]).sum():8.1f}')

# ---------- ขั้น 4 ----------
M1, G1 = Meff[0], Gam[0]
Vb1, ur1 = Vst[0, 0], U[-1, 0]
print('\nขั้น 4: SDOF เทียบเท่าโหมด 1')
print(f'  M1* = {M1:.1f} ตัน ({M1/(N*m)*100:.1f}% ของมวลรวม),  Gamma1*phi_roof = {G1:.4f}')
print(f'  แปลงจุด pushover (Vb, u_roof) -> (Sa, Sd):  Sa = Vb/M1* ,  Sd = u_roof/(Gamma1*phi_roof)')
print(f'  ตรวจ: Vb1={Vb1:.1f} kN, u_roof1={ur1*1e3:.2f} mm -> Sa={Vb1/M1/g:.3f} g, Sd={ur1/G1*1e3:.2f} mm')
print(f'  ต้องเท่ากับสเปกตรัม: Sa(T1)={San[0]/g:.3f} g, Sd=Sa/w1^2={San[0]/w_np[0]**2*1e3:.2f} mm')
