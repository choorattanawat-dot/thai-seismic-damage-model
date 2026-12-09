"""ตึกแถว 3 ชั้น RC frame (2D, SI: kN, m, s) - OpenSeesPy
วัสดุไทย: fc'=24 MPa (240 ksc), Ec=4700*sqrt(fc') MPa, SD40 fy=390 MPa, SR24 fy=235 MPa
ค่าตั้งต้น (แก้ได้): 4 ช่วง x 4 ม., สูงชั้น 3.5 ม., คอลัมน์ 0.30x0.30, คาน 0.20x0.40
แกนขนานความลึกอาคาร (ทิศยาว). แรงแผ่นดินไหวตาม มยผ.1301/1302-61 ELF: ใส่ Sds, Sd1 ของที่ตั้งเอง
"""
import math, numpy as np
import openseespy.opensees as ops

NB, L, NS, H = 4, 4.0, 3, 3.5
bc, hc = 0.30, 0.30
bb, hb = 0.20, 0.40
Bw = 4.0                      # ความกว้างตึกแถว (ม.) -> พื้นที่รับน้ำหนักต่อเฟรม = Bw/2 ครึ่ง+ข้างเคียง
fc = 24e3                     # kN/m2
Ec = 4700*math.sqrt(24)*1e3   # kN/m2  (~23,025 MPa)
Ecr = 0.7                     # ลด Ig (คอลัมน์) ; คาน 0.35 ตาม มยผ./ACI
DL_slab = 0.12*24 + 1.5       # พื้น 12 cm + ผิว/ฝ้า/ผนังเบา kN/m2
LL = 2.0                      # ที่พักอาศัย/พาณิชย์เบา kN/m2 (ชั้น 1 ร้านค้า ใช้ 4.0 ได้)
LLroof = 1.0
wall = 2.0*3.0                # ผนังก่ออิฐ ~2.0 kN/m2 x 3 ม. -> kN/m (ใส่บนคานทุกชั้น)

ops.wipe(); ops.model('basic','-ndm',2,'-ndf',3)
nid=lambda i,k: 100*k+i
for k in range(NS+1):
    for i in range(NB+1):
        ops.node(nid(i,k), i*L, k*H)
        if k==0: ops.fix(nid(i,0),1,1,1)
ops.geomTransf('PDelta',1); ops.geomTransf('Linear',2)
Ac,Ic = bc*hc, 0.7*bc*hc**3/12
Ab,Ib = bb*hb, 0.35*bb*hb**3/12
e=1
for k in range(NS):
    for i in range(NB+1):
        ops.element('elasticBeamColumn',e,nid(i,k),nid(i,k+1),Ac,Ec,Ic,1); e+=1
    for i in range(NB):
        ops.element('elasticBeamColumn',e,nid(i,k+1),nid(i+1,k+1),Ab,Ec,Ib,2); e+=1
# mass (t) at nodes, loads
g=9.81
def wline(k): # kN/m on beam at floor k (1..NS)
    q = (DL_slab + (LLroof if k==NS else LL)*0)  # DL เท่านั้น สำหรับมวล
    return q*Bw/2*1.0 + 0.2*0.4*24 + (0 if k==NS else wall)
Wfloor={}
ops.timeSeries('Linear',1); ops.pattern('Plain',1,1)
for k in range(1,NS+1):
    DL = DL_slab*Bw + 0.2*0.4*24 + (0 if k==NS else wall)      # kN/m ต่อเฟรม (พื้นที่รับ Bw)
    LLk = (LLroof if k==NS else LL)*Bw
    w = 1.2*DL+1.6*LLk
    for i in range(NB):
        eid = (k-1)*(2*NB+1) + (NB+1) + i + 1
        ops.eleLoad('-ele',eid,'-type','-beamUniform',-w)
    Wk = (DL + 0.0*LLk)*NB*L   # น้ำหนักแผ่นดินไหวต่อชั้น (DL) kN
    Wfloor[k]=Wk
    for i in range(NB+1):
        ops.mass(nid(i,k), Wk/g/(NB+1),0,0)
# gravity (factored 1.2D+1.6L)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr',1e-10,20); ops.algorithm('Newton')
ops.integrator('LoadControl',1.0); ops.analysis('Static'); ops.analyze(1)
ops.reactions()
Rb = sum(ops.nodeReaction(nid(i,0),2) for i in range(NB+1))
# modal
lam=ops.eigen('-fullGenLapack',3); T=[2*math.pi/math.sqrt(l) for l in lam]
print(f"Gravity 1.2D+1.6L base reaction = {Rb:.1f} kN; ΣW(DL)={sum(Wfloor.values()):.1f} kN")
print("T1,T2,T3 (s) =", [round(t,3) for t in T])
# ELF (placeholder spectrum -> ใส่ Sds/Sd1 จริงของที่ตั้ง)
Sds, Sd1, R, I, Ie = 0.40, 0.20, 3.0, 1.0, 1.0  # R=3 ตัวอย่าง (RC OMF) -- ตรวจกับ มยผ.
Ta = 0.0466*(NS*H)**0.9 if False else 0.0466*(NS*H)**0.9
Tuse = min(T[0], 1.4*Ta)
Cs = max(Sds/(R/I), 0.01); Cs = min(Cs, Sd1/(Tuse*(R/I)))
V = Cs*sum(Wfloor.values())
print(f"Ta={Ta:.3f}s Tuse={Tuse:.3f}s Cs={Cs:.4f} V={V:.1f} kN")

# ELF lateral: กระจายแรงตาม w*h^k
kx = 1.0 if Tuse<=0.5 else (2.0 if Tuse>=2.5 else 1+(Tuse-0.5)/2)
den=sum(Wfloor[k]*(k*H)**kx for k in Wfloor)
d0={k:ops.nodeDisp(nid(0,k),1) for k in range(NS+1)}
ops.loadConst('-time',0.0)
ops.timeSeries('Linear',2); ops.pattern('Plain',2,2)
F={}
for k in Wfloor:
    F[k]=V*Wfloor[k]*(k*H)**kx/den
    ops.load(nid(0,k),F[k],0,0)
ops.analyze(1)
Cd=3.0
print("ELF floor forces kN:",{k:round(v,1) for k,v in F.items()})
prev=0
for k in range(1,NS+1):
    d=ops.nodeDisp(nid(0,k),1)-d0[k]; dr=(d-prev)*Cd/I/H; prev=d
    print(f"Storey {k}: disp={d*1e3:.1f} mm  drift(x Cd)={dr*100:.2f}% (limit 2%)")

# ===== MDOF: Modal Response Spectrum Analysis (MRSA) + SRSS =====
def Sa_dpt(T):   # สเปกตรัมออกแบบรูปแบบ มยผ.1301/1302-61 (ไม่รวม TL)
    Ts=Sd1/Sds; T0=0.2*Ts
    if T<T0: return Sds*(0.4+0.6*T/T0)
    return Sds if T<=Ts else Sd1/T
nm=NS
lam=ops.eigen('-fullGenLapack',nm); Tn=[2*math.pi/math.sqrt(l) for l in lam]
m={k:Wfloor[k]/g for k in Wfloor}; Mtot=sum(m.values())
for p in (1,2): ops.remove('loadPattern',p)
ops.reset(); ops.wipeAnalysis()
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.algorithm('Linear'); ops.integrator('LoadControl',1.0); ops.analysis('Static')
Vb2=0; dr2={k:0 for k in m}; print("\nMode  T(s)   Sa(g)  Gamma  Meff%  Vb(kN)")
for n in range(nm):
    phi={k:ops.nodeEigenvector(nid(0,k),n+1,1) for k in m}
    L_=sum(m[k]*phi[k] for k in m); M_=sum(m[k]*phi[k]**2 for k in m)
    G=L_/M_; Meff=L_**2/M_; A=Sa_dpt(Tn[n])*g*I/R
    ops.timeSeries('Constant',10+n); ops.pattern('Plain',10+n,10+n)
    for k in m:
        Fk=G*phi[k]*m[k]*A
        for i in range(NB+1): ops.load(nid(i,k),Fk/(NB+1),0,0)
    ops.analyze(1); ops.reactions()
    Vb=-sum(ops.nodeReaction(nid(i,0),1) for i in range(NB+1)); Vb2+=Vb**2
    prev=0
    for k in sorted(m):
        d=ops.nodeDisp(nid(0,k),1); dr2[k]+=((d-prev)/H)**2; prev=d
    print(f"{n+1:>4} {Tn[n]:6.3f} {Sa_dpt(Tn[n]):6.3f} {G:6.3f} {100*Meff/Mtot:5.1f} {abs(Vb):7.1f}")
    ops.remove('loadPattern',10+n); ops.reset()
Vrsa=math.sqrt(Vb2); sc=max(1.0,0.85*V/Vrsa)   # สมมติเกณฑ์ปรับ 85% ของ ELF (ตรวจกับ มยผ.)
print(f"V_RSA(SRSS)={Vrsa:.1f} kN, V_ELF={V:.1f} kN, scale={sc:.3f}")
for k in sorted(m):
    print(f"Storey {k}: drift RSA x Cd x scale = {math.sqrt(dr2[k])*Cd/I*sc*100:.2f}% (limit 2%)")
