include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")
io=open(joinpath(STUDY,"analysis/operator_controls.csv"),"w")
println(io,"control,h,reference_fraction,velocity_error,streamfunction_error,normal_relative")
fs=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"))
for h in (.004,.008)
    a=physical_fields(fs,kbparams(),PhysicalLocal(h))
    for frac in (.1,.4)
        b=physical_fields(fs,kbparams(;frac),PhysicalLocal(h))
        v=shared_velocity(fs,fs,a,b)
        ve=maximum(norm(a.vs[l][i]-b.vs[l][i]) for (l,f) in enumerate(fs) for i in eachindex(f))
        pe=maximum(norm(a.psi[l][i]-b.psi[l][i]) for (l,f) in enumerate(fs) for i in eachindex(f))
        println(io,join(("auxiliary_fraction",h,frac,ve,pe,v.normal_rel),','));flush(io)
    end
end
# Independent closed-form unit-circle shell; periodic terms cancel from the
# correction. High-resolution smooth spline approximates the exact circle.
f=arclength_filament(define_curve(Ring();scale=1.,translate=(π,π,π)),128)
p=kbparams();q=GaussLegendre(20);lens=[arcpart(f,j,0.,1.,q) for j in eachindex(f)]
d=2π/128*.2;pref=GAMMA/(4π)
for h in (.004,.008,.016,.3)
    dv,dp=node_correction(f,1,p,PhysicalLocal(h;q=20,panels=8),lens)
    unit_t=normalize(f[1,Derivative(1)]);unit_b=normalize(cross(f[1,Derivative(1)],f[1,Derivative(2)]))
    delta_log=log(cot(h/4)/cot(d/4))
    exactv=pref*(log(h/d)+delta_log)*unit_b
    exactp=pref*(2log(h/d)+2delta_log-4(cos(h/2)-cos(d/2)))*unit_t
    println(io,join(("analytic_circle_shell",h,.2,norm(dv-exactv),norm(dp-exactp),NaN),','));flush(io)
end
close(io)
# Arc-boundary consistency at common targets including a multi-interval region.
f=arclength_filament(define_curve(Ring();scale=1.,translate=(π,π,π)),32);g=only(insert_midpoints([f]))
out=open(joinpath(STUDY,"analysis/arc_boundaries.csv"),"w")
println(out,"h,side,original_interval_offset,inserted_interval_offset,endpoint_position_error,original_arc_residual,inserted_arc_residual")
for h in (.004,.008,.016,.3),side in (-1,1)
    lf=[arcpart(f,j,0.,1.,q) for j in eachindex(f)];lg=[arcpart(g,j,0.,1.,q) for j in eachindex(g)]
    j,z=arc_boundary(f,1,h,side,q,lf);k,w=arc_boundary(g,1,h,side,q,lg)
    arc1=side==1 ? sum(lf[mod1(ii,length(f))] for ii=1:j-1;init=0.)+arcpart(f,j,0.,z,q) : sum(lf[mod1(ii,length(f))] for ii=j+1:0;init=0.)+arcpart(f,j,z,1.,q)
    arc2=side==1 ? sum(lg[mod1(ii,length(g))] for ii=1:k-1;init=0.)+arcpart(g,k,0.,w,q) : sum(lg[mod1(ii,length(g))] for ii=k+1:0;init=0.)+arcpart(g,k,w,1.,q)
    println(out,join((h,side,j-1,k-1,norm(f(mod1(j,length(f)),z)-g(mod1(k,length(g)),w)),arc1-h,arc2-h),','))
end
close(out)
