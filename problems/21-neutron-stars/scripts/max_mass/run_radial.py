from radial import *
import sys
print("single phase p=eps-1 (should cross zero at TOV pc=2.02910)")
eos=PW([(0.0,1.0,1.0)])
for pc in [1.0,1.8,2.0,2.0291,2.06,2.3,3.0]:
    w,M,R,s=omega0sq(eos,pc,"slow"); print(pc,"M=%.8f R=%.6f"%(M,R),"w0^2=",w)
