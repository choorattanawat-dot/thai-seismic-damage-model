"""ตรวจกำลังคาน/เสา ตึกแถว 3 ชั้น (SI: kN, m) - ใช้ค่าเดียวกับ shophouse3.py
แยก load case D, L, E แล้วรวม combo (ASCE7/มยผ.1301-61 แนวเดียวกัน):
 1.4D | 1.2D+1.6L | (1.2+0.2Sds)D+0.5L±E | (0.9-0.2Sds)D±E
คาน: หา As ต้องการ (singly reinforced, phi=0.9) + เฉือน (phi=0.75, ปลอก RB9 SR24)
เสา: P-M strain compatibility (Whitney), phi 0.65-0.90, เหล็กสมมติ 6-DB20
"""
import math
import openseespy.opensees as ops
NB,L,NS,H=4,4.0,3,3.5; bc=hc=0.30; bb,hb=0.20,0.40; Bw=4.0
fcM,fyM,fytM=24.0,390.0,235.0; fc=fcM*1e3; Ec=4700*math.sqrt(fcM)*1e3; Es=2e8
DLs=0.12*24+1.5; LL,LLr=2.0,1.0; wall=6.0; g=9.81
Sds,Sd1,R,I=0.40,0.20,3.0,1.0
cov=0.05; d=hb-cov; nbar,db=6,0.020; Ab1=math.pi*db**2/4
nid=lambda i,k:100*k+i; mid=lambda i,k:100*k+50+i

def build():
    ops.wipe(); ops.model('basic','-ndm',2,'-ndf',3)
    for k in range(NS+1):
        for i in range(NB+1):
            ops.node(nid(i,k),i*L,k*H)
            if k==0: ops.fix(nid(i,0),1,1,1)
        if k: [ops.node(mid(i,k),(i+.5)*L,k*H) for i in range(NB)]
    ops.geomTransf('PDelta',1); ops.geomTransf('Linear',2)
    cols,beams,e=[],[],1
    for k in range(NS):
        for i in range(NB+1):
            ops.element('elasticBeamColumn',e,nid(i,k),nid(i,k+1),bc*hc,Ec,0.7*bc*hc**3/12,1); cols.append((e,i,k+1)); e+=1
        for i in range(NB):
            for a,b in ((nid(i,k+1),mid(i,k+1)),(mid(i,k+1),nid(i+1,k+1))):
                ops.element('elasticBeamColumn',e,a,b,bb*hb,Ec,0.35*bb*hb**3/12,2); beams.append((e,i,k+1)); e+=1
    return cols,beams
W={k:(DLs*Bw+bb*hb*24+(0 if k==NS else wall))*NB*L for k in range(1,NS+1)}
T1=None
def run(case):
    global T1
    cols,beams=build(); ops.timeSeries('Linear',1); ops.pattern('Plain',1,1)
    for e,i,k in beams:
        D=DLs*Bw+bb*hb*24+(0 if k==NS else wall); Lk=(LLr if k==NS else LL)*Bw
        w={'D':D,'L':Lk}.get(case,0)
        if w: ops.eleLoad('-ele',e,'-type','-beamUniform',-w)
    if case=='E':
        for k in W: [ops.mass(nid(i,k),W[k]/g/(NB+1),0,0) for i in range(NB+1)]
        T1=2*math.pi/math.sqrt(ops.eigen('-fullGenLapack',1)[0])
        Ta=0.0466*(NS*H)**0.9; T=min(T1,1.4*Ta); Cs=min(Sds/(R/I),Sd1/(T*R/I))
        V=Cs*sum(W.values()); kx=1 if T<=.5 else min(2,1+(T-.5)/2)
        den=sum(W[k]*(k*H)**kx for k in W)
        for k in W: ops.load(nid(0,k),V*W[k]*(k*H)**kx/den,0,0)
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.algorithm('Linear'); ops.integrator('LoadControl',1); ops.analysis('Static'); ops.analyze(1)
    out={}
    for e,i,k in cols+beams: out[e]=ops.eleResponse(e,'localForce')
    return cols,beams,out
cols,beams,FD=run('D'); _,_,FL=run('L'); _,_,FE=run('E')
combos=[(1.4,0,0),(1.2,1.6,0)]+[(1.2+.2*Sds,.5,s) for s in (1,-1)]+[(.9-.2*Sds,0,s) for s in (1,-1)]
comb=lambda e,cd,cl,ce:[cd*a+cl*b+ce*c for a,b,c in zip(FD[e],FL[e],FE[e])]

# ---- beams ----
def As_req(Mu):  # Mu kN.m -> As mm2
    Rn=Mu/(0.9*bb*d**2)/1e3  # MPa
    x=1-2*Rn/(0.85*fcM)
    if x<0: return float('inf')
    return 0.85*fcM/fyM*(1-math.sqrt(x))*bb*d*1e6
Asmin=max(0.25*math.sqrt(fcM)/fyM,1.4/fyM)*bb*d*1e6
b1=0.85; rho_b=0.85*b1*fcM/fyM*600/(600+fyM); Asmax=0.75*rho_b*bb*d*1e6
phiVc=0.75*0.17*math.sqrt(fcM)*bb*d*1e3
Av=2*math.pi*0.009**2/4
print(f"T1={T1:.3f}s | Beam {bb*1e3:.0f}x{hb*1e3:.0f} d={d*1e3:.0f}mm  As,min={Asmin:.0f} As,max={Asmax:.0f} mm2  phiVc={phiVc:.1f} kN")
print("Floor Span  M-(kN.m) As_top  M+(kN.m) As_bot  Vu(kN)  s RB9(mm)")
bmap={}
for e,i,k in beams: bmap.setdefault((k,i),[]).append(e)
for (k,i),(e1,e2) in sorted(bmap.items()):
    Mneg=Mpos=Vu=0
    for c in combos:
        f1,f2=comb(e1,*c),comb(e2,*c)
        Mneg=min(Mneg,-f1[2],f2[5]); Mpos=max(Mpos,f1[5],-f2[2],-f1[2],f2[5]); Vu=max(Vu,abs(f1[1]),abs(f2[4]))
    At=max(As_req(-Mneg),Asmin); Ab=max(As_req(Mpos),Asmin)
    Vs=max(Vu/0.75-phiVc/0.75,0); smax=min(d/2,0.6)
    s=smax if Vs==0 else min(Av*fytM*1e3*d/Vs,smax)
    flag=' <-- เกิน As,max' if max(At,Ab)>Asmax else ''
    print(f"{k:>5} {i+1:>4} {Mneg:8.1f} {At:6.0f} {Mpos:8.1f} {Ab:6.0f} {Vu:7.1f} {s*1e3:6.0f}{flag}")

# ---- columns P-M ----
Ast=nbar*Ab1; dc=cov+0.009+db/2
layers=[(dc,Ast/2),(hc-dc,Ast/2)]
def PM(c):
    a=min(b1*c,hc); Cc=0.85*fc*a*bc; P=Cc; M=Cc*(hc/2-a/2)
    et=0
    for y,As in layers:
        es=0.003*(c-y)/c; fs=max(-fyM*1e3,min(fyM*1e3,Es*es))
        if y<a: fs-=0.85*fc
        P+=fs*As; M+=fs*As*(hc/2-y); et=max(et,-es)
    phi=0.65 if et<=fyM/2e5 else (0.9 if et>=0.005 else 0.65+0.25*(et-fyM/2e5)/(0.005-fyM/2e5))
    return phi*P,phi*M
curve=[PM(c) for c in [hc*x/200 for x in range(1,1200)]]
Pmax=0.8*0.65*(0.85*fc*(bc*hc-Ast)+fyM*1e3*Ast)
def phiMn_at(P):
    best=None
    for (p1,m1),(p2,m2) in zip(curve,curve[1:]):
        if (p1-P)*(p2-P)<=0 and p1!=p2:
            m=m1+(m2-m1)*(P-p1)/(p2-p1); best=m if best is None else max(best,m)
    return best or 0
print(f"\nColumn {bc*1e3:.0f}x{hc*1e3:.0f} 6-DB20 (rho={Ast/(bc*hc)*100:.2f}%)  phiPn,max={Pmax:.0f} kN")
print("Storey Line  Pu(kN)  Mu(kN.m) phiMn  D/C")
worst={}
for e,i,k in cols:
    for c in combos:
        f=comb(e,*c); Pu=f[0]; Mu=max(abs(f[2]),abs(f[5]))
        r=Pu/Pmax if Pu>Pmax else Mu/max(phiMn_at(Pu),1e-9)
        if r>worst.get((k,i),(0,))[0]: worst[(k,i)]=(r,Pu,Mu,phiMn_at(Pu))
for (k,i),(r,Pu,Mu,pm) in sorted(worst.items()):
    print(f"{k:>6} {i+1:>4} {Pu:7.1f} {Mu:8.1f} {pm:6.1f} {r:5.2f}{'  <-- ไม่ผ่าน' if r>1 else ''}")
