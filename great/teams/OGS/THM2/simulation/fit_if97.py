import numpy as np
from iapws import IAPWS97
P=9.0
T=np.linspace(15,300,58); x=T/100
rho=[];cp=[];mu=[];bp=[];bT=[]
for t in T:
    w=IAPWS97(T=t+273.15,P=P); rho.append(w.rho); cp.append(w.cp*1e3); mu.append(w.mu)
    d=0.05; a=IAPWS97(T=t+273.15,P=P+d).rho; b=IAPWS97(T=t+273.15,P=P-d).rho
    bp.append((a-b)/(2*d*1e6)/w.rho)
rho,cp,mu,bp=map(np.array,(rho,cp,mu,bp))
def fit(y,deg,log=False):
    yy=np.log(y) if log else y
    c=np.polyfit(x,yy,deg); f=np.polyval(c,x); f=np.exp(f) if log else f
    return c,np.max(np.abs(f/y-1))*100
for name,y,deg,log in (("RHO",rho,6,False),("CP",cp,8,False),("LNMU",mu,6,True),("LNBP",bp,6,True)):
    c,e=fit(y,deg,log); print(f"{name}_POLY = {list(np.round(c,10))}  # max err {e:.3f} %")
for t in (15,300):
    w=IAPWS97(T=t+273.15,P=P); print(t, w.rho, w.cp*1e3, w.mu)
print("rho 15C 1atm", IAPWS97(T=288.15,P=0.101325).rho, "cp", IAPWS97(T=288.15,P=0.101325).cp*1e3)
print("beta_p 300", bp[-1], "beta_p 15", bp[0])
