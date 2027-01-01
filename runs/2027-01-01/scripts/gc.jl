using PadeTaylor, Painleve, Printf
setprecision(BigFloat,320) do
 airy_edge_poles(1,3); 
 t1=@elapsed airy_edge_poles(1,30)
 for m in (Threads.nthreads(),2Threads.nthreads())
 g=Base.gc_num().total_time; al=@allocated 0
 t=@elapsed fetch.([Threads.@spawn(airy_edge_poles(1+k/100,30)) for k in 1:m])
 @printf("threads %d: one %.1f s; %d together %.1f s, gc %.1f s, pauses %d\n",Threads.nthreads(),t1,m,t,(Base.gc_num().total_time-g)/1e9,Base.gc_num().pause); flush(stdout)
 end
end
