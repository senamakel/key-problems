from radial import *
from twin import eosAD
eos=eosAD(0.2,4.0)
print("EOS A: eps=1+p (p<1/5), 5+p (p>=1/5).  w0^2 in eps0 units, G=c=1")
print("pc       mode   res(rtol,r0)         w0^2            M          R        scale=M/R^3")
for pc in [0.2001,0.25,0.5,0.9,1.0,1.5,2.0,3.0,5.0,9.0,9.0875,10.0,12.0]:
    for mode in ["slow","rapid"]:
        out=[]
        for rt,r0 in [(1e-10,1e-4),(1e-12,1e-5)]:
            w,M,R,s=omega0sq(eos,pc,mode,rtol=rt,r0=r0); out.append(w)
        fm=lambda w:"None" if w is None else "%+.6e"%w
        print("%-8g %-6s %s | %s   M=%.7f R=%.6f %.4g"%(pc,mode,fm(out[0]),fm(out[1]),M,R,s))
