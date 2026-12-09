# -*- coding: utf-8 -*-
"""
Pushover อาคาร RC 3 ชั้น 2 ช่วงเสา (โครง 2 มิติ) ด้วย OpenSeesPy
หน่วย SI: kN, m, kPa (= kN/m²), ตัน (= kN·s²/m)

โครงสคริปต์ยึดตามตัวอย่างทางการของ OpenSeesPy "RCFrameGravity" + "RCFramePushover"
(fiber section, Concrete01 / Steel01, forceBeamColumn + Lobatto, gravity -> loadConst -> pushover)
แต่ขยายเป็นอาคาร 3 ชั้น และใช้ขนาด/วัสดุแบบอาคาร RC เตี้ยของไทยที่ไม่ได้ออกแบบรับแผ่นดินไหว
ค่าทั้งหมดเป็น "ค่าสมมติเพื่อการเรียนรู้" ยังไม่ใช่อาคารตัวแทนจริงของวิทยานิพนธ์

รัน:  python pushover_rc3.py
ผลลัพธ์: pushover_rc3.png, pushover_rc3.csv และตารางตรวจสอบที่หน้าจอ
"""
import math
import csv
import openseespy.opensees as ops
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# 1) ข้อมูลอาคาร (แก้ตรงนี้เพื่อเปลี่ยนอาคาร)
# ---------------------------------------------------------------------------
SPANS = [4.0, 4.0]            # ความยาวช่วงคาน (m) -> 2 ช่วง, 3 แนวเสา
STORY_H = [3.5, 3.0, 3.0]     # ความสูงแต่ละชั้น (m)

# วัสดุ: คอนกรีต fc' = 240 ksc (~24 MPa), เหล็ก SD40 (fy = 400 MPa)
FC = 24_000.0                 # kPa
EPS_C0 = 0.002
FY = 400_000.0                # kPa
ES = 200e6                    # kPa
B_HARD = 0.01                 # strain hardening ratio ของเหล็ก

# หน้าตัด (m) และเหล็กเสริม
COL = dict(b=0.25, h=0.25, cover=0.04, nbar_face=2, Abar=2.01e-4)   # เสา 25x25 ซม. 4-DB16
BEAM = dict(b=0.20, h=0.40, cover=0.04, nbar_face=2, Abar=2.01e-4)  # คาน 20x40 ซม. บน 2-DB16 ล่าง 2-DB16

# น้ำหนักบรรทุกแนวดิ่งบนคาน (kN/m): พื้น 5 kPa x ความกว้างรับน้ำหนัก 4 m
W_FLOOR = 20.0
W_ROOF = 12.0
G = 9.81

# Pushover
ROOF_DRIFT_MAX = 0.04         # ดันจนการเคลื่อนตัวยอด = 4% ของความสูงอาคาร
DU = 0.001                    # ขั้นการเคลื่อนตัว (m)

# เกณฑ์ความเสียหายตาม drift ระหว่างชั้น (HAZUS, อาคาร C1L แบบ Pre-Code)
DAMAGE_STATES = {"Slight": 0.0040, "Moderate": 0.0064, "Extensive": 0.0160, "Complete": 0.0400}


# ---------------------------------------------------------------------------
# 2) ฟังก์ชันสร้าง fiber section (เหมือนตัวอย่างทางการ: แกนคอนกรีตถูกโอบรัด + ผิวคอนกรีต + เหล็กบน/ล่าง)
# ---------------------------------------------------------------------------
def fiber_section(tag, sec, mat_core, mat_cover, mat_steel, nf=12):
    b, h, c = sec["b"], sec["h"], sec["cover"]
    y1, z1 = h / 2.0, b / 2.0
    As_face = sec["nbar_face"] * sec["Abar"]
    ops.section("Fiber", tag)
    # แกนคอนกรีต (core)
    ops.patch("rect", mat_core, nf, 1, -y1 + c, -z1 + c, y1 - c, z1 - c)
    # ผิวคอนกรีต (cover) 4 ด้าน
    ops.patch("rect", mat_cover, nf, 1, -y1, -z1, y1, -z1 + c)
    ops.patch("rect", mat_cover, nf, 1, -y1, z1 - c, y1, z1)
    ops.patch("rect", mat_cover, 2, 1, -y1, -z1 + c, -y1 + c, z1 - c)
    ops.patch("rect", mat_cover, 2, 1, y1 - c, -z1 + c, y1, z1 - c)
    # เหล็กเสริม ด้านบนและด้านล่าง
    n = sec["nbar_face"]
    ops.layer("straight", mat_steel, n, sec["Abar"], y1 - c, z1 - c, y1 - c, -z1 + c)
    ops.layer("straight", mat_steel, n, sec["Abar"], -y1 + c, z1 - c, -y1 + c, -z1 + c)
    return As_face


def define_materials():
    # Concrete01(tag, fpc, epsc0, fpcu, epscu) ค่าลบ = แรงอัด, รับแรงดึงไม่ได้
    # อาคารเก่าในไทยเหล็กปลอกห่าง -> การโอบรัดต่ำ จึงให้แกนแข็งแรงกว่าผิวเพียงเล็กน้อย
    ops.uniaxialMaterial("Concrete01", 1, -1.1 * FC, -1.1 * EPS_C0, -0.2 * FC, -0.008)  # core
    ops.uniaxialMaterial("Concrete01", 2, -FC, -EPS_C0, 0.0, -0.004)                     # cover
    ops.uniaxialMaterial("Steel01", 3, FY, ES, B_HARD)


# ---------------------------------------------------------------------------
# 3) สร้างแบบจำลองโครงข้อแข็ง
# ---------------------------------------------------------------------------
def build_model():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    xs = [0.0]
    for L in SPANS:
        xs.append(xs[-1] + L)
    ys = [0.0]
    for h in STORY_H:
        ys.append(ys[-1] + h)
    ncol, nlev = len(xs), len(ys)

    def nid(i, j):              # i = แนวเสา, j = ระดับชั้น (0 = ฐาน)
        return 100 * j + i + 1

    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            ops.node(nid(i, j), x, y)
    for i in range(ncol):
        ops.fix(nid(i, 0), 1, 1, 1)   # ฐานยึดแน่น

    define_materials()
    fiber_section(1, COL, 1, 2, 3)
    fiber_section(2, BEAM, 1, 2, 3)

    ops.geomTransf("PDelta", 1)       # เสา: รวมผล P-Delta
    ops.geomTransf("Linear", 2)       # คาน
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.beamIntegration("Lobatto", 2, 2, 5)

    cols, beams = [], []
    e = 1
    for j in range(nlev - 1):
        for i in range(ncol):
            ops.element("forceBeamColumn", e, nid(i, j), nid(i, j + 1), 1, 1)
            cols.append((e, j))
            e += 1
    for j in range(1, nlev):
        for i in range(ncol - 1):
            ops.element("forceBeamColumn", e, nid(i, j), nid(i + 1, j), 2, 2)
            beams.append((e, j))
            e += 1

    # มวล: น้ำหนักบนคานแต่ละชั้นแบ่งลงจุดต่อ (แนวราบ)
    level_W = {}
    for j in range(1, nlev):
        w = W_ROOF if j == nlev - 1 else W_FLOOR
        Wj = 0.0
        for i in range(ncol):
            trib = (SPANS[i - 1] / 2 if i > 0 else 0) + (SPANS[i] / 2 if i < ncol - 1 else 0)
            Wn = w * trib
            ops.mass(nid(i, j), Wn / G, 1e-6, 1e-6)
            Wj += Wn
        level_W[j] = Wj
    return dict(xs=xs, ys=ys, nid=nid, cols=cols, beams=beams, level_W=level_W, ncol=ncol, nlev=nlev)


# ---------------------------------------------------------------------------
# 4) วิเคราะห์น้ำหนักแนวดิ่ง (gravity) แบบเดียวกับ RCFrameGravity: LoadControl 10 ขั้น
# ---------------------------------------------------------------------------
def gravity(m):
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for e, j in m["beams"]:
        w = W_ROOF if j == m["nlev"] - 1 else W_FLOOR
        ops.eleLoad("-ele", e, "-type", "-beamUniform", -w)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-10, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    ok = ops.analyze(10)
    if ok != 0:
        raise RuntimeError("gravity analysis failed")
    ops.loadConst("-time", 0.0)       # ล็อกน้ำหนักแนวดิ่งไว้ก่อนดันด้านข้าง
    ops.wipeAnalysis()


def base_reactions(m):
    ops.reactions()
    V = sum(ops.nodeReaction(m["nid"](i, 0), 1) for i in range(m["ncol"]))
    N = sum(ops.nodeReaction(m["nid"](i, 0), 2) for i in range(m["ncol"]))
    return V, N


# ---------------------------------------------------------------------------
# 5) Pushover แบบ RCFramePushover: แรงด้านข้าง ∝ มวล x ความสูง, DisplacementControl ที่ยอด
# ---------------------------------------------------------------------------
def pushover(m):
    H = m["ys"][-1]
    nlev = m["nlev"]
    wh = {j: m["level_W"][j] * m["ys"][j] for j in range(1, nlev)}
    s = sum(wh.values())
    Fshape = {j: wh[j] / s for j in wh}          # ผลรวม = 1 -> λ ของ pattern = base shear โดยตรง

    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for j, f in Fshape.items():
        # กระจายแรงแต่ละชั้นลงจุดต่อเท่า ๆ กัน
        for i in range(m["ncol"]):
            ops.load(m["nid"](i, j), f / m["ncol"], 0.0, 0.0)

    ctrl = m["nid"](0, nlev - 1)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-8, 100)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", ctrl, 1, DU)
    ops.analysis("Static")

    rows = []
    u_target = ROOF_DRIFT_MAX * H
    lev_nodes = [m["nid"](0, j) for j in range(nlev)]
    while ops.nodeDisp(ctrl, 1) < u_target:
        ok = ops.analyze(1)
        if ok != 0:   # ลองวิธีแก้สมการอื่นเมื่อไม่ลู่เข้า
            for alg, du in [("ModifiedNewton", DU), ("KrylovNewton", DU), ("Newton", DU / 10), ("KrylovNewton", DU / 10)]:
                ops.algorithm(alg)
                ops.integrator("DisplacementControl", ctrl, 1, du)
                ok = ops.analyze(1)
                if ok == 0:
                    break
            ops.algorithm("Newton")
            ops.integrator("DisplacementControl", ctrl, 1, DU)
            if ok != 0:
                print("หยุดที่ roof disp =", ops.nodeDisp(ctrl, 1))
                break
        V, _ = base_reactions(m)
        lam = ops.getLoadFactor(2)
        u = [ops.nodeDisp(n, 1) for n in lev_nodes]
        drifts = [(u[j + 1] - u[j]) / STORY_H[j] for j in range(nlev - 1)]
        rows.append(dict(roof=u[-1], V=-V, lam=lam, drifts=drifts))
    return rows


# ---------------------------------------------------------------------------
# 6) Moment-curvature ของหน้าตัด (ใช้ตรวจสอบกำลังเทียบกับการคำนวณมือ)
# ---------------------------------------------------------------------------
def moment_curvature(sec, P, phi_max=0.15, n=1500):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    define_materials()
    fiber_section(1, sec, 1, 2, 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, 1, 0)
    ops.element("zeroLengthSection", 1, 1, 2, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -P, 0.0, 0.0)          # แรงอัดตามแนวแกน
    ops.integrator("LoadControl", 0.0)
    ops.system("SparseGeneral", "-piv")
    ops.test("NormUnbalance", 1e-9, 50)
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.algorithm("Newton")
    ops.analysis("Static")
    ops.analyze(1)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(2, 0.0, 0.0, 1.0)
    ops.integrator("DisplacementControl", 2, 3, phi_max / n)
    Mmax = 0.0
    for _ in range(n):
        if ops.analyze(1) != 0:
            break
        Mmax = max(Mmax, ops.getLoadFactor(2))
    return Mmax


def hand_moment_capacity(sec, P):
    """กำลังโมเมนต์แบบ ACI stress block (0.85fc', β1) ไม่มี φ, รวมเหล็กอัด, หาแกนสะเทินด้วย bisection"""
    b, h, c0 = sec["b"], sec["h"], sec["cover"]
    As = sec["nbar_face"] * sec["Abar"]
    d, dp = h - c0, c0
    beta1 = 0.85
    ecu = 0.003

    def forces(c):
        a = min(beta1 * c, h)
        Cc = 0.85 * FC * a * b
        fs_c = max(-FY, min(FY, ES * ecu * (c - dp) / c))   # เหล็กอัด (+ = อัด)
        fs_t = max(-FY, min(FY, ES * ecu * (d - c) / c))    # เหล็กดึง (+ = ดึง)
        return a, Cc, fs_c, fs_t

    lo, hi = 1e-4, h
    for _ in range(200):
        c = 0.5 * (lo + hi)
        a, Cc, fs_c, fs_t = forces(c)
        net = Cc + As * fs_c - As * fs_t - P
        if net > 0:
            hi = c
        else:
            lo = c
    a, Cc, fs_c, fs_t = forces(c)
    yc = h / 2
    return Cc * (yc - a / 2) + As * fs_c * (yc - dp) + As * fs_t * (d - yc)


# ---------------------------------------------------------------------------
# 7) รันทั้งหมด + ตรวจสอบ
# ---------------------------------------------------------------------------
def main():
    checks = []

    m = build_model()
    gravity(m)
    _, N = base_reactions(m)
    W_total = sum(m["level_W"].values())
    checks.append(("ผลรวมแรงปฏิกิริยาแนวดิ่ง = น้ำหนักทั้งหมด (kN)", W_total, N, 0.01))

    # แรงตามแนวแกนในเสาชั้น 1 (ใช้หากำลังโมเมนต์เสา)
    col_P = []
    for e, j in m["cols"]:
        if j == 0:
            col_P.append(-ops.eleResponse(e, "basicForce")[0])   # + = อัด
    rows = pushover(m)

    # ตรวจสมดุล: base shear จาก reaction = แรงด้านข้างที่ใส่ (λ)
    worst = max(abs(r["V"] - r["lam"]) / max(abs(r["lam"]), 1e-9) * 100 for r in rows[5:])
    checks.append(("สมดุลแนวราบทุกขั้น: |V_reaction - ΣF| สูงสุด (%)", 0.0, worst, 0.01, "pct"))

    Vmax = max(r["V"] for r in rows)
    roof_at_Vmax = next(r["roof"] for r in rows if r["V"] == Vmax)

    # กำลังโมเมนต์เสา: OpenSees moment-curvature vs คำนวณมือ (เสาภายใน)
    P_int = max(col_P)
    M_os = moment_curvature(COL, P_int)
    M_hand = hand_moment_capacity(COL, P_int)
    checks.append((f"Mn เสาภายใน (P = {P_int:.1f} kN) [kN·m]", M_hand, M_os, 10.0))

    # กลไกชั้นอ่อน (soft story) ชั้น 1: V ≈ Σ(M_top + M_bot)/h1 (เทียบอันดับขนาด)
    M_cols = [moment_curvature(COL, P) for P in col_P]
    # ลบผล P-Delta: W x drift ชั้น 1 ณ จุด Vmax (สมดุลโมเมนต์ของชั้น 1)
    drift1 = next(r["drifts"][0] for r in rows if r["V"] == Vmax)
    V_mech = sum(2 * Mc for Mc in M_cols) / STORY_H[0] - W_total * drift1
    checks.append(("V สูงสุด vs กลไกชั้นอ่อนชั้น 1 หัก P-Delta (kN)", V_mech, Vmax, 10.0))

    # บันทึก CSV
    with open("pushover_rc3.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["roof_disp_m", "roof_drift", "base_shear_kN"] + [f"drift_story{k+1}" for k in range(len(STORY_H))])
        H = m["ys"][-1]
        for r in rows:
            w.writerow([f"{r['roof']:.5f}", f"{r['roof']/H:.5f}", f"{r['V']:.3f}"] + [f"{d:.5f}" for d in r["drifts"]])

    # ระดับความเสียหาย: drift ระหว่างชั้นสูงสุดถึงเกณฑ์ HAZUS ที่ roof disp เท่าไร
    ds_points = {}
    for name, lim in DAMAGE_STATES.items():
        for r in rows:
            if max(r["drifts"]) >= lim:
                ds_points[name] = (r["roof"], r["V"])
                break

    # กราฟ
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot([r["roof"] * 100 for r in rows], [r["V"] for r in rows], color="#1f4e79", lw=2)
    colors = {"Slight": "#2e7d32", "Moderate": "#f9a825", "Extensive": "#ef6c00", "Complete": "#c62828"}
    for name, (u, V) in ds_points.items():
        ax.plot(u * 100, V, "o", color=colors[name], ms=8, label=f"{name} (IDR {DAMAGE_STATES[name]*100:.2f}%)")
    ax.set_xlabel("Roof displacement (cm)")
    ax.set_ylabel("Base shear (kN)")
    ax.set_title("Pushover: 3-storey RC frame (non-ductile, illustrative)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("pushover_rc3.png", dpi=150)

    # รายงาน
    print("\n=== ผล Pushover ===")
    print(f"น้ำหนักอาคาร (โครง 1 แนว) W = {W_total:.1f} kN")
    print(f"แรงเฉือนฐานสูงสุด Vmax = {Vmax:.1f} kN  (Vmax/W = {Vmax/W_total:.3f}) ที่ roof disp = {roof_at_Vmax*100:.1f} cm")
    last = rows[-1]
    print("drift ระหว่างชั้นตอนท้าย:", ", ".join(f"ชั้น {k+1}: {d*100:.2f}%" for k, d in enumerate(last["drifts"])))
    print("\nจุดที่ถึงระดับความเสียหาย (HAZUS C1L Pre-Code, ใช้ drift ระหว่างชั้นสูงสุด):")
    for name, (u, V) in ds_points.items():
        print(f"  {name:9s} roof = {u*100:6.2f} cm, V = {V:6.1f} kN")

    print("\n=== ตารางตรวจสอบ ===")
    print(f"{'รายการ':58s} {'อ้างอิง':>10s} {'OpenSees':>10s} {'%DIFF':>8s}  เกณฑ์")
    for c in checks:
        if len(c) == 5:
            name, ref, val, tol, _ = c
            diff = val
        else:
            name, ref, val, tol = c
            diff = abs(val - ref) / abs(ref) * 100
        flag = "ผ่าน" if diff <= tol else "ไม่ผ่าน"
        print(f"{name:58s} {ref:10.3f} {val:10.3f} {diff:8.3f}  ≤{tol}% {flag}")


if __name__ == "__main__":
    main()
