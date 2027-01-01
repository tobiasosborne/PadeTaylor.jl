using Distributed
addprocs(7; exeflags=["--threads=1","--gcthreads=1"])
@everywhere using PadeTaylor, Painleve, Spectra, Arblib, Printf
@everywhere using Arblib: Arb
@everywhere setprecision(BigFloat,320)
ps=airy_edge_poles(1,1000); println("poles ready"); flush(stdout)
js=[1000,900,800,700,600,500,400]
@sync for (w,j) in zip(workers(),js)
 @async begin
  x=real(ps[j].location); r=ps[j].error
  t=@elapsed ok=remotecall_fetch(w,x,r,j) do x,r,j
   setprecision(Arb,192) do
    try enclose_crossing(1,x;radius=r,n=ceil(Int,1.05sqrt(abs(x))*(20-x)/2)+60,endpoint=20).level catch e; sprint(showerror,e) end
   end
  end
  @printf("pole %d at %.6f, radius %.1e: level %s, %.0f s\n",j,x,r,ok,t); flush(stdout)
 end
end
