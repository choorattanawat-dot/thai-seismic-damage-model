# -*- coding: utf-8 -*-
"""
หน้าเว็บสำหรับรัน pushover อาคาร RC (ใช้แบบจำลองใน pushover_rc3.py)
รัน:  streamlit run app.py      (หรือดับเบิลคลิก run_app.bat บน Windows)
"""
import io
import csv
import streamlit as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import pushover_rc3 as p

st.set_page_config(page_title="Pushover อาคาร RC", layout="wide")
st.title("Pushover อาคาร RC (OpenSeesPy)")
st.caption("โครงข้อแข็ง 2 มิติ, fiber section, Concrete01/Steel01 · ค่าเริ่มต้นเป็นค่าสมมติเพื่อการเรียนรู้")

# ---------------------------------------------------------------------------
# ข้อมูลนำเข้า
# ---------------------------------------------------------------------------
sb = st.sidebar
sb.header("รูปทรงอาคาร")
n_story = sb.number_input("จำนวนชั้น", 1, 10, 3)
h_ground = sb.number_input("ความสูงชั้นล่าง (m)", 2.5, 6.0, 3.5, 0.1)
h_typ = sb.number_input("ความสูงชั้นอื่น (m)", 2.5, 5.0, 3.0, 0.1)
n_bay = sb.number_input("จำนวนช่วงเสา", 1, 6, 2)
span = sb.number_input("ความยาวช่วงเสา (m)", 2.0, 10.0, 4.0, 0.5)

sb.header("วัสดุ")
fc_ksc = sb.number_input("fc' คอนกรีต (ksc)", 100, 500, 240, 10)
fy_mpa = sb.number_input("fy เหล็กเสริม (MPa)", 200, 600, 400, 10)

def bar_area(db_mm):
    return 3.14159265 * (db_mm / 1000) ** 2 / 4

sb.header("เสา")
c1, c2 = sb.columns(2)
col_b = c1.number_input("กว้าง (m)", 0.15, 1.0, 0.25, 0.05, key="cb")
col_h = c2.number_input("ลึก (m)", 0.15, 1.0, 0.25, 0.05, key="ch")
c1, c2 = sb.columns(2)
col_n = c1.number_input("เหล็กต่อด้าน (เส้น)", 2, 8, 2, key="cn")
col_db = c2.selectbox("ขนาดเหล็ก (มม.)", [12, 16, 20, 25, 28], index=1, key="cd")

sb.header("คาน")
c1, c2 = sb.columns(2)
beam_b = c1.number_input("กว้าง (m)", 0.15, 1.0, 0.20, 0.05, key="bb")
beam_h = c2.number_input("ลึก (m)", 0.2, 1.5, 0.40, 0.05, key="bh")
c1, c2 = sb.columns(2)
beam_n = c1.number_input("เหล็กบน/ล่าง (เส้น)", 2, 8, 2, key="bn")
beam_db = c2.selectbox("ขนาดเหล็ก (มม.)", [12, 16, 20, 25, 28], index=1, key="bd")

sb.header("น้ำหนักบนคาน")
w_floor = sb.number_input("ชั้นทั่วไป (kN/m)", 0.0, 100.0, 20.0, 1.0)
w_roof = sb.number_input("หลังคา (kN/m)", 0.0, 100.0, 12.0, 1.0)

sb.header("การวิเคราะห์")
drift_max = sb.number_input("ดันถึง roof drift (%)", 0.5, 10.0, 4.0, 0.5)
du_mm = sb.number_input("ขั้นการดัน (มม.)", 0.1, 10.0, 1.0, 0.1)

with sb.expander("เกณฑ์ความเสียหาย (drift ระหว่างชั้น, %)"):
    st.caption("ค่าเริ่มต้น: HAZUS อาคาร C1L แบบ Pre-Code")
    ds = {
        "Slight": st.number_input("Slight", 0.05, 10.0, 0.40, 0.01),
        "Moderate": st.number_input("Moderate", 0.05, 10.0, 0.64, 0.01),
        "Extensive": st.number_input("Extensive", 0.05, 10.0, 1.60, 0.01),
        "Complete": st.number_input("Complete", 0.05, 20.0, 4.00, 0.01),
    }

run = sb.button("▶ รันการวิเคราะห์", type="primary", use_container_width=True)


# ---------------------------------------------------------------------------
# การวิเคราะห์
# ---------------------------------------------------------------------------
def analyse(prm):
    p.SPANS = [prm["span"]] * prm["n_bay"]
    p.STORY_H = [prm["h_ground"]] + [prm["h_typ"]] * (prm["n_story"] - 1)
    p.FC = prm["fc_ksc"] * 98.0665           # ksc -> kPa
    p.FY = prm["fy_mpa"] * 1000.0            # MPa -> kPa
    p.COL = dict(b=prm["col_b"], h=prm["col_h"], cover=0.04, nbar_face=prm["col_n"], Abar=bar_area(prm["col_db"]))
    p.BEAM = dict(b=prm["beam_b"], h=prm["beam_h"], cover=0.04, nbar_face=prm["beam_n"], Abar=bar_area(prm["beam_db"]))
    p.W_FLOOR, p.W_ROOF = prm["w_floor"], prm["w_roof"]
    p.ROOF_DRIFT_MAX = prm["drift_max"] / 100
    p.DU = prm["du_mm"] / 1000
    p.DAMAGE_STATES = {k: v / 100 for k, v in prm["ds"].items()}

    m = p.build_model()
    p.gravity(m)
    _, N = p.base_reactions(m)
    W = sum(m["level_W"].values())
    col_P = [-p.ops.eleResponse(e, "basicForce")[0] for e, j in m["cols"] if j == 0]
    rows = p.pushover(m)
    if not rows:
        raise RuntimeError("pushover ไม่ลู่เข้าตั้งแต่ขั้นแรก")
    H = m["ys"][-1]

    Vmax = max(r["V"] for r in rows)
    i_peak = next(i for i, r in enumerate(rows) if r["V"] == Vmax)
    eq = max(abs(r["V"] - r["lam"]) / max(abs(r["lam"]), 1e-9) * 100 for r in rows[min(5, len(rows) - 1):])

    P_int = max(col_P)
    M_os = p.moment_curvature(p.COL, P_int)
    M_hand = p.hand_moment_capacity(p.COL, P_int)
    M_cols = [p.moment_curvature(p.COL, P) for P in col_P]
    drift1 = rows[i_peak]["drifts"][0]
    V_mech = sum(2 * Mc for Mc in M_cols) / p.STORY_H[0] - W * drift1

    ds_pts = {}
    for name, lim in p.DAMAGE_STATES.items():
        for i, r in enumerate(rows):
            if max(r["drifts"]) >= lim:
                ds_pts[name] = (r["roof"], r["V"], i > i_peak)
                break

    checks = [
        ("ผลรวมแรงปฏิกิริยาแนวดิ่ง = น้ำหนักทั้งหมด (kN)", W, N, abs(N - W) / W * 100, 0.01),
        ("สมดุลแนวราบทุกขั้น |V − ΣF| สูงสุด (%)", 0.0, eq, eq, 0.01),
        (f"Mn เสาภายใน P = {P_int:.0f} kN (kN·m): มือ vs fiber", M_hand, M_os, abs(M_os - M_hand) / M_hand * 100, 10.0),
        ("Vmax vs กลไกชั้นอ่อนชั้น 1 หัก P-Delta (kN) [ใช้ได้เมื่อเสาอ่อนกว่าคาน]", V_mech, Vmax, abs(Vmax - V_mech) / V_mech * 100, 10.0),
    ]
    return dict(rows=rows, W=W, H=H, Vmax=Vmax, i_peak=i_peak, ds_pts=ds_pts, checks=checks, nst=len(p.STORY_H))


if run:
    prm = dict(n_story=n_story, h_ground=h_ground, h_typ=h_typ, n_bay=n_bay, span=span, fc_ksc=fc_ksc,
               fy_mpa=fy_mpa, col_b=col_b, col_h=col_h, col_n=col_n, col_db=col_db, beam_b=beam_b,
               beam_h=beam_h, beam_n=beam_n, beam_db=beam_db, w_floor=w_floor, w_roof=w_roof,
               drift_max=drift_max, du_mm=du_mm, ds=ds)
    with st.spinner("กำลังวิเคราะห์..."):
        try:
            st.session_state["res"] = analyse(prm)
        except Exception as ex:
            st.session_state.pop("res", None)
            st.error(f"การวิเคราะห์ล้มเหลว: {ex}")

res = st.session_state.get("res")
if not res:
    st.info("กรอกข้อมูลอาคารทางซ้าย แล้วกด **รันการวิเคราะห์**")
    st.stop()

rows, W, H, Vmax, ip = res["rows"], res["W"], res["H"], res["Vmax"], res["i_peak"]

# ---------------------------------------------------------------------------
# ผลลัพธ์
# ---------------------------------------------------------------------------
k1, k2, k3, k4 = st.columns(4)
k1.metric("น้ำหนักโครง 1 แนว W", f"{W:.0f} kN")
k2.metric("แรงเฉือนฐานสูงสุด", f"{Vmax:.1f} kN")
k3.metric("Vmax / W", f"{Vmax / W:.3f}")
k4.metric("roof disp ที่ Vmax", f"{rows[ip]['roof'] * 100:.1f} cm")

st.warning("ช่วงหลังจุดสูงสุด (สีเทา) ขึ้นกับขนาดขั้นการดัน (localization) ยังไม่ควรนำไปใช้ จนกว่าจะปรับ regularization")

left, right = st.columns([3, 2])
with left:
    fig, ax = plt.subplots(figsize=(7, 4.3))
    x = [r["roof"] * 100 for r in rows]
    y = [r["V"] for r in rows]
    ax.plot(x[: ip + 1], y[: ip + 1], color="#1f4e79", lw=2, label="pushover")
    ax.plot(x[ip:], y[ip:], color="#9e9e9e", lw=2, label="หลังจุดสูงสุด (ยังไม่น่าเชื่อถือ)")
    colors = {"Slight": "#2e7d32", "Moderate": "#f9a825", "Extensive": "#ef6c00", "Complete": "#c62828"}
    for name, (u, V, post) in res["ds_pts"].items():
        ax.plot(u * 100, V, "o", color=colors.get(name, "k"), ms=8, mfc="white" if post else colors.get(name, "k"),
                label=name + (" (หลังจุดสูงสุด)" if post else ""))
    ax.set_xlabel("Roof displacement (cm)")
    ax.set_ylabel("Base shear (kN)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, prop={"family": ["Tahoma", "Leelawadee UI", "DejaVu Sans"]})
    fig.tight_layout()
    st.pyplot(fig)

with right:
    fig2, ax2 = plt.subplots(figsize=(4, 4.3))
    nst = res["nst"]
    for idx, lab, col in [(ip, "ที่ Vmax", "#1f4e79"), (len(rows) - 1, "ตอนท้าย", "#9e9e9e")]:
        d = [v * 100 for v in rows[idx]["drifts"]]
        ax2.step([0] + d, list(range(nst + 1)), where="pre", color=col, lw=2, label=lab)
    ax2.set_xlabel("Inter-storey drift (%)")
    ax2.set_ylabel("Storey")
    ax2.set_yticks(range(nst + 1))
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8, prop={"family": ["Tahoma", "Leelawadee UI", "DejaVu Sans"]})
    fig2.tight_layout()
    st.pyplot(fig2)

st.subheader("ระดับความเสียหาย")
st.table([{"ระดับ": n, "roof disp (cm)": f"{u * 100:.2f}", "V (kN)": f"{V:.1f}",
           "หมายเหตุ": "หลังจุดสูงสุด" if post else ""} for n, (u, V, post) in res["ds_pts"].items()])

st.subheader("ตารางตรวจสอบ")
st.table([{"รายการ": n, "อ้างอิง": f"{a:.3f}", "OpenSees": f"{b:.3f}", "%DIFF": f"{d:.3f}",
           "ผล": "✅ ผ่าน" if d <= tol else "⚠️ ไม่ผ่าน"} for n, a, b, d, tol in res["checks"]])

buf = io.StringIO()
w = csv.writer(buf)
w.writerow(["roof_disp_m", "roof_drift", "base_shear_kN"] + [f"drift_story{k + 1}" for k in range(res["nst"])])
for r in rows:
    w.writerow([f"{r['roof']:.5f}", f"{r['roof'] / H:.5f}", f"{r['V']:.3f}"] + [f"{d:.5f}" for d in r["drifts"]])
st.download_button("⬇ ดาวน์โหลดผล (CSV)", buf.getvalue().encode("utf-8-sig"), "pushover_result.csv", "text/csv")
