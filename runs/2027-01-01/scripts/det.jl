# time and convergence of one Newton step at far poles
using Spectra, Arblib, Printf
using Arblib: Arb
bits,s,n=parse(Int,ARGS[1]),parse(Float64,ARGS[2]),parse(Int,ARGS[3])
setprecision(Arb,bits)
Spectra._airy_newton(inv(1+exp(Arb(1))),Arb(-5.0),Arb(23),AiryRule(40))
tr=@elapsed rule=AiryRule(n)
t=inv(1+exp(Arb(1)))
tm=@elapsed Spectra._airy_matrix(Arb(s),18-Arb(s),rule)
ts=@elapsed d=Spectra._airy_newton(t,Arb(s),18-Arb(s),rule)
@printf("bits %d s %g n %d: rule %.1f matrix %.1f step total %.1f s; step %s\n",bits,s,n,tr,tm,ts,string(d))
