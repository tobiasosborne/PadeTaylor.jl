using PadeTaylor, Painleve, Printf
setprecision(BigFloat,320) do
global ref=airy_edge_poles(0,33)
end
for K in (20,24,30), gt in (1e-22,1e-26,1e-28)
 A=airy_edge(0;kernel=PadeKernel(K,K),germ_tol=gt)
 t=@elapsed r=cover!(A,Segment(center(A[1]),complex(-29.0)))
 q=sort([p for p in poles(A) if real(p.location)>-29 && abs(imag(p.location))<1e-8];by=p->-real(p.location))
 m=min(length(q),33)
 @printf("K %d gt %.0e seed %.3f (%.0e): %s %d charts %.2f s, %d poles, err %.1e stated %.1e\n",K,gt,real(center(A[1])),PadeTaylor._inherited(A[1]),r.reason,length(A),t,length(q),maximum(i->abs(q[i].location-ref[i].location),1:m;init=0.0),maximum(p->p.error,q;init=0.0))
end
