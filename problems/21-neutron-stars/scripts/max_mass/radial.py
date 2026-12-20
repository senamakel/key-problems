"""Fundamental radial mode omega0^2 (Chandrasekhar / Gondek-Haensel-Zdunik 1997 form) for piecewise EOS with
c_s^2=dp/deps (adiabatic index Gamma=(eps+p)/p*c_s^2, equilibrium = adiabatic here), G=c=1, eps0=1 units.
State: xi=dr/r, Dp=Lagrangian pressure perturbation. Junction at density jump:
 slow : xi and Dp continuous (fluid elements keep their phase; interface follows the fluid)
 rapid: Dp continuous; xi_out = xi_in + Dp/g*(1/(eps_in+p)-1/(eps_out+p)), g=(m+4 pi r^3 p)/(r(r-2m))
        (interface stays at p=p_t, baryon flux through it conserved, h continuous). Derived in REPORT section."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from tov import PW
PI=np.pi
def cs2(eos,p):
    i=max(np.searchsorted(eos.pb,p,side='right')-1,0); return eos.segs[i][2]
def background_nu(eos,pc,rtol,r0):
    """pass 1: get R, M, nu(R) with nu(0)=0"""
    ec=eos.eps(pc)
    def f(r,y):
        p,m,nu=y
        if p<=0: return [0,0,0]
        e=eos.eps(p); g=(m+4*PI*r**3*p)/(r*(r-2*m)); return [-(e+p)*g,4*PI*r*r*e,2*g]
    y=[pc,4/3*PI*ec*r0**3,0.0]; r=r0; segr=[]
    bps=sorted([b for b in eos.pb if 0<b<pc],reverse=True)
    for b in bps+[0.0]:
        bb=b if b>0 else 1e-9*pc   # stop 1e-9*pc above the surface (error O(1e-9))
        ev=lambda r,y,bb=bb:y[0]-bb
        ev.terminal=True; ev.direction=-1
        sol=solve_ivp(f,[r,1e3],y,events=ev,rtol=rtol,atol=[1e-14*pc,1e-30,1e-30],method="DOP853")
        r=sol.t_events[0][0]; y=sol.y_events[0][0].copy(); segr.append(r)
        if b>0: y[0]=b*(1-1e-15)
    return r,y[1],y[2],segr
def F(w2,eos,pc,mode,rtol=1e-11,r0=1e-5,nuc=None,info=None):
    R,M,nuR,_=info
    nu_c=np.log(1-2*M/R)-nuR
    ec=eos.eps(pc)
    def f(r,y):
        p,m,nu,xi,Dp=y
        if p<=0: return [0]*5
        e=eos.eps(p); c=cs2(eos,p); g=(m+4*PI*r**3*p)/(r*(r-2*m)); el=1/(1-2*m/r)
        pp=-(e+p)*g
        dxi=-(3*xi+Dp/((e+p)*c))/r + g*xi
        dDp=xi*(w2*el*np.exp(-(nu+nu_c))*(e+p)*r-4*pp-8*PI*el*(e+p)*p*r+r*pp*pp/(e+p))+Dp*(-g-4*PI*(e+p)*r*el)
        return [pp,4*PI*r*r*e,2*g,dxi,dDp]
    c0=cs2(eos,pc)
    y=[pc,4/3*PI*ec*r0**3,0.0,1.0,-3*(ec+pc)*c0]; r=r0
    bps=sorted([b for b in eos.pb if 0<b<pc],reverse=True)
    for b in bps+[0.0]:
        bb=b if b>0 else 1e-9*pc
        ev=lambda r,y,bb=bb:y[0]-bb
        ev.terminal=True; ev.direction=-1
        sol=solve_ivp(f,[r,1e3],y,events=ev,rtol=rtol,atol=[1e-14*pc,1e-30,1e-30,1e-14,1e-14*pc],method="DOP853")
        r=sol.t_events[0][0]; y=sol.y_events[0][0].copy()
        if b>0:   # junction at the jump
            p,m,nu,xi,Dp=y; e_out=eos.eps(b*(1-1e-15)); e_in=eos.eps(b*(1+1e-15)) 
            if mode=="rapid":
                g=(m+4*PI*r**3*b)/(r*(r-2*m)); xi=xi+Dp/(g*r)*(1/(e_in+b)-1/(e_out+b))   # zeta=xi*r jumps by Dp/g*(...)
            # slow: nothing changes
            y=np.array([b*(1-1e-15),m,nu,xi,Dp])
    return y[4]   # Dp at the surface (must vanish)
def omega0sq(eos,pc,mode,rtol=1e-11,r0=1e-5,grid=None):
    info=background_nu(eos,pc,rtol,r0)
    R,M=info[0],info[1]
    scale=M/R**3   # natural frequency^2 scale
    ws=np.linspace(-3,6,181)*scale*np.ones(1)  if grid is None else grid
    ws=np.linspace(-40,40,401)*scale
    Fs=[F(w,eos,pc,mode,rtol,r0,info=info) for w in ws]
    for i in range(len(ws)-1):
        if Fs[i]*Fs[i+1]<0:
            return brentq(lambda w:F(w,eos,pc,mode,rtol,r0,info=info),ws[i],ws[i+1],xtol=1e-14*scale,rtol=1e-13),M,R,scale
    return None,M,R,scale
