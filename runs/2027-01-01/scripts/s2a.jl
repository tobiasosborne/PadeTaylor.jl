using PadeTaylor, Painleve, Printf
P=PadeTaylor
setprecision(BigFloat,320) do
 for (E,X) in ((1.0,-3.0),((parse(Float64,a),parse(Float64,ARGS[1])) for a in ARGS[2:end])...)
 th=@elapsed A=pii_airy(sqrt(1+exp(big(E)));T=BigFloat)
 t=@elapsed r=cover!(A,Segment(center(A[1]),complex(big(X)));maxcharts=10^5,tasks=1)
 tp=@elapsed ps=poles(A;tasks=1)
 q=sort([p for p in ps if abs(imag(p.location))<1e-3 && real(p.location)>X];by=p->-real(p.location))
 @printf("E=%g from %.2f (%.0e) head %.1f s, to %.0f: %s %d charts %.1f s rejected %d; poles %d in %.1f s\n",E,real(center(A[1])),P._inherited(A[1]),th,X,r.reason,length(A),t,r.rejected,length(q),tp)
 isempty(q)&&continue
 @printf("   count %.2f; |im| %.1e |res²-1| %.1e stated %.1e inherited %.1e\n",2/3/pi*abs(X)^1.5,maximum(p->abs(imag(p.location)),q),maximum(p->abs(p.residue^2-1),q),maximum(p->p.error,q),maximum(P._inherited,A))
 flush(stdout)
 end
end
