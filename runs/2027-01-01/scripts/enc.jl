using Spectra, Arblib, PadeTaylor, Painleve, Printf
using Arblib: Arb
setprecision(BigFloat,320) do; setprecision(Arb,192) do
 for (s,n) in ((-5,96),(-20,150),(-60,340),(-60,380),(-120,820),(-280,2700))
  println(s," ",n," ",Float64(log10(Spectra._airy_quadrature_error(Arb(s),Arb(20),n))))
 end
 ps=airy_edge_poles(1,100)
 for j in (1,2,10,30,60,100)
  x=real(ps[j].location); n=ceil(Int,1.05*sqrt(abs(x))*(20-x)/2)+60
  t=@elapsed e=enclose_crossing(1,x;radius=ps[j].error,n,endpoint=20)
  @printf("j %d x %.3f n %d radius %.1e: level %d, %.1f s\n",j,x,n,ps[j].error,e.level,t);flush(stdout)
 end
end;end
