using PadeTaylor, Painleve, Printf
setprecision(BigFloat,320) do
 for E in parse.(Int,ARGS)
  l = E > 0 ? cbrt((3E / 4)^2) : -cbrt((3E / sqrt(8))^2)
  try; p=airy_edge_poles(E,1)[1]; x=real(p.location); @printf("E %d x1 %.10f law %.4f ratio %.4f stated %.0e\n",E,x,l,x/l,p.error); catch e; println(E," ",sprint(showerror,e)); end
 end
end
