"""MDOF shear building แบบ interactive (Streamlit + OpenSeesPy)
รัน: ดับเบิลคลิก run_mdof.bat  หรือ  streamlit run mdof_app.py
หน่วย kN, m, s ; มวล = ตัน (kN*s^2/m)
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import streamlit as st
import streamlit.components.v1 as components
import openseespy.opensees as ops

plt.rcParams['font.family'] = ['Tahoma', 'DejaVu Sans']
G = 9.81
COL = ['#1f6f8b', '#c4572a', '#6a7f2a', '#8a4f9e', '#a08a1c']
st.set_page_config(page_title='MDOF ทีละขั้น', layout='wide')


def ops_eigen(m, k):
    """โมเดล 1 มิติ: สปริง zeroLength ต่อระหว่างชั้น -> w (rad/s), phi (ชั้นบนสุด = 1)"""
    N = len(m)
    ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0); ops.fix(0, 1)
    for i in range(1, N + 1):
        ops.node(i, 0.0); ops.mass(i, float(m[i - 1]))
        ops.uniaxialMaterial('Elastic', i, float(k[i - 1]))
        ops.element('zeroLength', i, i - 1, i, '-mat', i, '-dir', 1)
    w = np.sqrt(np.array(ops.eigen('-fullGenLapack', N)))
    phi = np.array([[ops.nodeEigenvector(i, j, 1) for j in range(1, N + 1)] for i in range(1, N + 1)])
    return w, phi / phi[-1, :]


def np_eigen(m, k):
    N = len(m)
    K = np.zeros((N, N))
    for i in range(N):
        K[i, i] += k[i]
        if i + 1 < N:
            K[i, i] += k[i + 1]; K[i, i + 1] -= k[i + 1]; K[i + 1, i] -= k[i + 1]
    s = 1 / np.sqrt(m)
    w2, V = np.linalg.eigh(K * np.outer(s, s))
    phi = V * s[:, None]
    return np.sqrt(w2), phi / phi[-1, :], K


# ---------------- แถบควบคุม ----------------
sb = st.sidebar
sb.header('1. โครงสร้าง')
N = sb.radio('จำนวนชั้น', [1, 2, 3, 4, 5], index=2, horizontal=True)
m, k = np.zeros(N), np.zeros(N)
for i in range(N - 1, -1, -1):
    c1, c2 = sb.columns(2)
    m[i] = c1.slider(f'm{i+1} (ตัน)', 20, 300, 100, 5, key=f'm{i}')
    k[i] = c2.slider(f'k{i+1} (kN/m)', 5000, 100000, 40000, 1000, key=f'k{i}')
sb.header('2. Response spectrum')
Sa_max = sb.slider('Sa,max (g)', 0.1, 1.5, 0.6, 0.05)
Tc = sb.slider('Tc (s)', 0.2, 1.5, 0.5, 0.05)
zeta = sb.slider('ความหน่วง ζ (สำหรับ CQC)', 0.01, 0.20, 0.05, 0.01)
Sa = lambda T: (Sa_max if T <= Tc else Sa_max * Tc / T) * G

# ---------------- คำนวณ ----------------
w, phi = ops_eigen(m, k)
w_np, phi_np, K = np_eigen(m, k)
T = 2 * np.pi / w
M = np.diag(m)
L = phi.T @ m
Mn = np.einsum('ij,ij->j', phi, M @ phi)
Gam, Meff = L / Mn, L**2 / Mn
San = np.array([Sa(t) for t in T])
U = phi * Gam * San / w**2
F = (M @ phi) * Gam * San
Vst = np.cumsum(F[::-1], axis=0)[::-1]
b = w[None, :] / w[:, None]
rho = 8 * zeta**2 * (1 + b) * b**1.5 / ((1 - b**2)**2 + 4 * zeta**2 * b * (1 + b)**2)
srss = lambda R: np.sqrt((R**2).sum(axis=1))
cqc = lambda R: np.sqrt(np.einsum('in,nm,im->i', R, rho, R))

# ---------------- หน้าจอ ----------------
st.title('MDOF ทีละขั้น')
st.caption('Shear building: มวลกองที่พื้น ปรับค่าด้านซ้ายแล้ว OpenSeesPy คำนวณใหม่ทันที')
st.latex(r'M\ddot u + C\dot u + Ku = -M\iota\,\ddot u_g \;\;\rightarrow\;\; (K-\omega^2 M)\phi = 0')

c = st.columns(4)
c[0].metric('คาบหลัก T₁', f'{T[0]:.3f} s')
c[1].metric('มวลมีผลโหมด 1', f'{Meff[0]/m.sum()*100:.1f} %')
c[2].metric('Vb SRSS', f'{srss(Vst)[0]:.0f} kN')
c[3].metric('Vb CQC', f'{cqc(Vst)[0]:.0f} kN')

st.subheader('3. Mode shape')
y = np.arange(N + 1)
fig, axs = plt.subplots(1, N, figsize=(2.4 * N, 3.4), sharey=True, squeeze=False)
for j, ax in enumerate(axs[0]):
    x = np.r_[0, phi[:, j]]
    ax.plot(np.zeros(N + 1), y, '--', color='#aab', lw=1)
    ax.plot(x, y, '-', color=COL[j], lw=2)
    ax.plot(x[1:], y[1:], 's', color=COL[j], ms=11)
    for i in range(N):
        ax.annotate(f'{phi[i, j]:.2f}', (x[i + 1], y[i + 1]), textcoords='offset points', xytext=(9, -3), fontsize=8)
    a = np.abs(phi[:, j]).max() * 1.6
    ax.set_xlim(-a, a); ax.set_yticks(y); ax.set_title(f'Mode {j+1}\nT = {T[j]:.3f} s', color=COL[j], fontsize=10)
    ax.set_xticks([]); ax.spines[['top', 'right', 'bottom']].set_visible(False)
axs[0][0].set_ylabel('storey')
fig.tight_layout(); st.pyplot(fig); plt.close(fig)

with st.expander('ดูการสั่นของโหมด (animation)', expanded=True):
    sel = st.radio('โหมด', list(range(1, N + 1)), horizontal=True) - 1
    fa, ax = plt.subplots(figsize=(3.2, 3.6))
    a = np.abs(phi[:, sel]).max() * 1.4
    ax.set_xlim(-a, a); ax.set_ylim(-0.1, N + 0.4); ax.set_xticks([]); ax.set_yticks(y)
    ax.spines[['top', 'right', 'bottom']].set_visible(False)
    ax.axhline(0, color='#667', lw=2); ax.plot(np.zeros(N + 1), y, '--', color='#aab', lw=1)
    ln, = ax.plot([], [], '-', color=COL[sel], lw=2)
    pt, = ax.plot([], [], 's', color=COL[sel], ms=14)
    ax.set_title(f'Mode {sel+1}  T = {T[sel]:.3f} s', color=COL[sel], fontsize=10)

    def frame(i):
        x = np.r_[0, phi[:, sel]] * np.sin(2 * np.pi * i / 24)
        ln.set_data(x, y); pt.set_data(x[1:], y[1:])
        return ln, pt
    ani = FuncAnimation(fa, frame, frames=24, interval=60, blit=True)
    components.html(ani.to_jshtml(default_mode='loop'), height=520)
    plt.close(fa)

st.subheader('4. ผล modal (OpenSeesPy)')
st.dataframe(pd.DataFrame({
    'โหมด': np.arange(1, N + 1), 'T (s)': T.round(4), 'f (Hz)': (1 / T).round(3),
    'Γ': Gam.round(4), 'Meff/M': (Meff / m.sum()).round(4),
    'Sa (g)': (San / G).round(3), 'Vb (kN)': Vst[0].round(1)}), hide_index=True)
err = max(np.abs(w - w_np).max() / w.max(), np.abs(phi - phi_np).max())
st.caption(f'ตรวจ: OpenSeesPy เทียบ numpy ต่างกันสูงสุด {err:.1e} · ผลรวม Meff/M = {Meff.sum()/m.sum():.4f} (ต้องเท่ากับ 1)')

st.subheader('5. รวมโหมด: SRSS เทียบ CQC')
fl = np.arange(N, 0, -1)
st.dataframe(pd.DataFrame({
    'ชั้น': fl, 'u SRSS (mm)': (srss(U) * 1e3)[::-1].round(2), 'u CQC (mm)': (cqc(U) * 1e3)[::-1].round(2),
    'V SRSS (kN)': srss(Vst)[::-1].round(1), 'V CQC (kN)': cqc(Vst)[::-1].round(1),
    'V บวกสัมบูรณ์ (kN)': np.abs(Vst).sum(axis=1)[::-1].round(1)}), hide_index=True)
with st.expander('สัมประสิทธิ์ ρ ของ CQC'):
    st.dataframe(pd.DataFrame(rho.round(4), index=[f'โหมด {i+1}' for i in range(N)], columns=[f'โหมด {i+1}' for i in range(N)]))

st.subheader('6. SDOF เทียบเท่าโหมด 1 (ใช้กับ pushover / fragility)')
c1, c2 = st.columns([1, 1])
with c1:
    st.latex(r'S_a = \frac{V_b}{M_1^*} \qquad S_d = \frac{u_{roof}}{\Gamma_1\,\phi_{roof,1}}')
    st.write(f'M₁* = **{Meff[0]:.1f} ตัน**, Γ₁ = **{Gam[0]:.4f}**')
    st.write(f'โหมด 1: Vb = {Vst[0,0]:.1f} kN, u_roof = {U[-1,0]*1e3:.2f} mm '
             f'แปลงได้ Sa = **{Vst[0,0]/Meff[0]/G:.3f} g**, Sd = **{U[-1,0]/Gam[0]*1e3:.2f} mm**')
with c2:
    Tt = np.linspace(0.02, 3, 300)
    Sat = np.array([Sa(t) for t in Tt])
    f2, ax = plt.subplots(figsize=(4.2, 3))
    ax.plot(Sat / (2 * np.pi / Tt)**2 * 1e3, Sat / G, color='#555', lw=1.5, label='spectrum (ADRS)')
    for j in range(N):
        ax.plot(San[j] / w[j]**2 * 1e3, San[j] / G, 'o', color=COL[j], label=f'mode {j+1}')
    ax.plot([0, San[0] / w[0]**2 * 1e3], [0, San[0] / G], '-', color=COL[0], lw=1)
    ax.set_xlabel('Sd (mm)'); ax.set_ylabel('Sa (g)'); ax.set_xlim(0, San[0] / w[0]**2 * 1e3 * 2)
    ax.legend(fontsize=7); ax.grid(alpha=.3); f2.tight_layout(); st.pyplot(f2); plt.close(f2)
