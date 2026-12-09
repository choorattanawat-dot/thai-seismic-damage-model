"""
เสา RC ต้นเดียว ดัดสองแกน: เทียบตัวคำนวณในหน้าเว็บ (JS) กับ OpenSeesPy 3 มิติ
หน่วย kN, m, kPa

1) หน้าตัด: zeroLengthSection 3D บังคับความโค้งตามมุม theta ที่แรงอัด P คงที่ -> Mmax, (Mx, My)
   ใช้ fiber ตารางเดียวกับหน้าเว็บทุกเซลล์ (คำสั่ง fiber) เพื่อตรวจว่าตัวแก้สมการในหน้าเว็บถูก
2) เสาทั้งต้น: forceBeamColumn 3D + PDelta ฐานยึดแน่น หัวเสาหมุนไม่ได้แต่เลื่อนได้ (sway)
   ดันหัวเสาตามมุม theta ด้วยการบังคับการเคลื่อนตัว (sp) 2 แบบ:
   a) Lobatto 5 จุด (แบบเดียวกับโครง 3 ชั้น)  b) HingeRadau ความยาว Lp เท่ากับในหน้าเว็บ

รัน: python column3d_compare.py   -> พิมพ์ตาราง + บันทึก column3d_compare.json / .csv
"""
import json, math, csv, sys
import openseespy.opensees as ops

# ---------------- ข้อมูลเสา (ค่าเริ่มต้นในหน้าเว็บ) ----------------
I = dict(b=0.25, h=0.25, c=0.04, nb=2, nh=2, db=0.016, fy=400000.0, dt=0.006, fyt=240000.0,
         s=0.20, H=3.5, nseg=2)
FC = 245 * 98.0665          # 245 ksc -> kPa
NU = NV = 20                # ตาราง fiber เดียวกับหน้าเว็บ

def bars(I):
    L = []; uh = I['h']/2 - I['c']; vb = I['b']/2 - I['c']; A = math.pi*I['db']**2/4
    for su in (1, -1):
        for i in range(I['nb']):
            L.append((su*uh, -vb + 2*vb*i/(I['nb']-1), A))
    for sv in (1, -1):
        for j in range(1, I['nh']-1):
            L.append((-uh + 2*uh*j/(I['nh']-1), sv*vb, A))
    return L

def mander(I, fc):
    At = math.pi*I['dt']**2/4; bc = I['b']-2*I['c']+I['db']; dc = I['h']-2*I['c']+I['db']
    B = bars(I); Ast = sum(x[2] for x in B); rcc = Ast/(bc*dc)
    wb = bc/(I['nb']-1)-I['db']; wh = dc/(I['nh']-1)-I['db']
    sw = 2*(I['nb']-1)*wb**2 + 2*(I['nh']-1)*wh**2; sp = I['s']-I['dt']
    ke = max(0.0, (1-sw/(6*bc*dc))*(1-sp/(2*bc))*(1-sp/(2*dc))/(1-rcc))
    rb = 2*At/(I['s']*dc); rh = 2*At/(I['s']*bc); fl = ke*I['fyt']*(rb+rh)/2; r = fl/fc
    fcc = fc*(-1.254+2.254*math.sqrt(1+7.94*r)-2*r)
    ecc = 0.002*(1+5*(fcc/fc-1)); ecu = min(0.05, 0.004+1.4*(rb+rh)*I['fyt']*0.09/fcc)
    return dict(fcc=fcc, ecc=ecc, ecu=ecu)

MC = mander(I, FC)

def materials():
    ops.uniaxialMaterial('Concrete01', 1, -MC['fcc'], -MC['ecc'], -0.2*MC['fcc'], -MC['ecu'])   # core
    ops.uniaxialMaterial('Concrete01', 2, -FC, -0.002, 0.0, -0.004)                            # cover
    ops.uniaxialMaterial('Steel01', 3, I['fy'], 200e6, 0.01)

def fiber_section(tag, swap=False):
    """fiber ตาราง NU x NV เหมือนหน้าเว็บ; (y, z) ของ OpenSees = (u, v) หรือสลับเมื่อ swap"""
    ops.section('Fiber', tag, '-GJ', 1.0e6)
    b, h, c = I['b'], I['h'], I['c']
    du, dv = h/NU, b/NV
    for i in range(NU):
        for j in range(NV):
            u = -h/2 + du*(i+0.5); v = -b/2 + dv*(j+0.5)
            core = abs(u) < h/2-c and abs(v) < b/2-c
            y, z = (v, u) if swap else (u, v)
            ops.fiber(y, z, du*dv, 1 if core else 2)
    for (u, v, A) in bars(I):
        y, z = (v, u) if swap else (u, v)
        ops.fiber(y, z, A, 3)

# ---------------- 1) หน้าตัด ----------------
def section_mphi(P, th_deg, phi_max=0.12, n=240):
    th = math.radians(th_deg)
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    materials(); fiber_section(1)
    ops.node(1, 0, 0, 0); ops.node(2, 0, 0, 0)
    ops.fix(1, 1, 1, 1, 1, 1, 1); ops.fix(2, 0, 1, 1, 1, 0, 0)
    ops.element('zeroLengthSection', 1, 1, 2, 1)
    ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, -P, 0, 0, 0, 0, 0)
    ops.system('BandGeneral'); ops.numberer('Plain'); ops.constraints('Transformation')
    ops.test('NormDispIncr', 1e-10, 100); ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0); ops.analysis('Static'); ops.analyze(1); ops.loadConst('-time', 0.0)
    # ความโค้ง: section deformation = [eps, kz, ky]; eps = e0 - y*kz + z*ky
    # ต้องการ eps = e0 - phi*(u cos + v sin) โดย y=u, z=v  -> kz = phi cos, ky = -phi sin
    ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2)
    ops.sp(2, 6, phi_max*math.cos(th)); ops.sp(2, 5, -phi_max*math.sin(th))
    ops.integrator('LoadControl', 1.0/n); ops.algorithm('Newton')
    best = (0, 0, 0)
    for _ in range(n):
        if ops.analyze(1) != 0:
            ops.algorithm('ModifiedNewton', '-initial')
            if ops.analyze(1) != 0:
                break
            ops.algorithm('Newton')
        f = ops.eleResponse(1, 'section', 'force')     # [N, Mz, My]
        Mu, Mv = f[1], -f[2]
        Mt = Mu*math.cos(th) + Mv*math.sin(th)
        if Mt > best[0]:
            best = (Mt, Mu, Mv)
    return best

# ---------------- 2) เสาทั้งต้น ----------------
def column_push(P, th_deg, integ='Lobatto', Lp=None, EIeff=None, dmax=0.12, n=600):
    th = math.radians(th_deg); H = I['H']
    ops.wipe(); ops.model('basic', '-ndm', 3, '-ndf', 6)
    materials()
    # element ตามแกน Z; vecxz=(1,0,0) -> local z = global X, local y = -global Y
    # ให้ global X (ทิศ u) ตรงกับ local z  -> fiber (y,z) = (v,u)
    fiber_section(1, swap=True)
    ops.node(1, 0, 0, 0); ops.node(2, 0, 0, H)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    if I['nseg'] == 2:
        ops.fix(2, 0, 0, 0, 1, 1, 1)      # sway: หมุนไม่ได้ เลื่อนได้
    else:
        ops.fix(2, 0, 0, 0, 0, 0, 1)      # เสายื่น
    ops.geomTransf('PDelta', 1, 1, 0, 0)
    if integ == 'Lobatto':
        ops.beamIntegration('Lobatto', 1, 1, 5)
    else:
        Ec = 4700*math.sqrt(FC/1000)*1000; A = I['b']*I['h']; Ig = I['b']*I['h']**3/12
        ops.section('Elastic', 2, Ec, A, EIeff/Ec, EIeff/Ec, Ec/2.4, 1.0)
        ops.beamIntegration('HingeRadau', 1, 1, Lp, 1, Lp, 2)
    ops.element('forceBeamColumn', 1, 1, 2, 1, 1, '-iter', 50, 1e-12)
    ops.timeSeries('Constant', 1); ops.pattern('Plain', 1, 1); ops.load(2, 0, 0, -P, 0, 0, 0)
    ops.system('BandGeneral'); ops.numberer('RCM'); ops.constraints('Transformation')
    ops.test('NormDispIncr', 1e-9, 100); ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1); ops.analysis('Static'); ops.analyze(10); ops.loadConst('-time', 0.0)
    ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2)
    ops.sp(2, 1, dmax*math.cos(th)); ops.sp(2, 2, dmax*math.sin(th))
    ops.integrator('LoadControl', 1.0/n)
    out = []
    for k in range(n):
        ok = ops.analyze(1)
        if ok != 0:
            for alg in (('ModifiedNewton', '-initial'), ('KrylovNewton',)):
                ops.algorithm(*alg); ok = ops.analyze(1)
                if ok == 0:
                    break
            ops.algorithm('Newton')
            if ok != 0:
                break
        ops.reactions()
        Rx, Ry = ops.nodeReaction(1, 1), ops.nodeReaction(1, 2)
        V = -(Rx*math.cos(th) + Ry*math.sin(th))
        out.append((dmax*(k+1)/n, V))
    return out

def summarize(curve):
    if not curve:
        return dict(Vmax=0, d_at_Vmax=0, d80=None)
    i = max(range(len(curve)), key=lambda k: curve[k][1]); Vm = curve[i][1]
    d80 = None
    for d, V in curve[i:]:
        if V < 0.8*Vm:
            d80 = d; break
    return dict(Vmax=Vm, d_at_Vmax=curve[i][0], d80=d80)

if __name__ == '__main__':
    import io, contextlib
    res = dict(input=I, fc=FC, mander=MC, section=[], column=[])
    print('Mander: fcc/fc = %.3f, ecu = %.4f' % (MC['fcc']/FC, MC['ecu']))
    print('\n1) หน้าตัด Mmax (kN·m) ตามทิศ theta')
    for P in (0, 225, 600):
        for th in (0, 45, 90):
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                Mt, Mu, Mv = section_mphi(P, th)
            res['section'].append(dict(P=P, th=th, M=Mt, Mx=Mu, My=Mv))
            print('P=%4d th=%2d  M=%.2f  (Mx=%.2f, My=%.2f)' % (P, th, Mt, Mu, Mv))
    Lp = float(sys.argv[1]) if len(sys.argv) > 1 else 0.28
    EIeff = float(sys.argv[2]) if len(sys.argv) > 2 else None
    print('\n2) เสา P=225 kN, H=%.1f m sway  (Lp=%.3f m, EIeff=%s)' % (I['H'], Lp, EIeff))
    for th in (0, 45):
        for integ in ('Lobatto', 'HingeRadau'):
            if integ == 'HingeRadau' and EIeff is None:
                continue
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                cv = column_push(225, th, integ, Lp, EIeff)
            s = summarize(cv); s.update(th=th, integ=integ, curve=cv[::10])
            res['column'].append(s)
            print('th=%2d %-10s Vmax=%.2f kN at %.2f cm, 80%% drop at %s cm' % (
                th, integ, s['Vmax'], s['d_at_Vmax']*100, 'none' if s['d80'] is None else '%.2f' % (s['d80']*100)))
    json.dump(res, open('column3d_compare.json', 'w'), indent=1)
    with open('column3d_compare.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['P', 'theta', 'M', 'Mx', 'My'])
        for r in res['section']:
            w.writerow([r['P'], r['th'], round(r['M'], 3), round(r['Mx'], 3), round(r['My'], 3)])
