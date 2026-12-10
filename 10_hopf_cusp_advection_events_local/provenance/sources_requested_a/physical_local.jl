# Study-local correction; does not edit/replace the installed periodic operator.
# h is the arclength on EACH side of the target. See DERIVATION.txt.
using VortexPasta.Quadratures: quadrature
struct PhysicalLocal{Q}
    h::Float64
    quad::Q
    panels::Int
end
PhysicalLocal(h; q=10, panels=4) = PhysicalLocal(Float64(h),GaussLegendre(q),panels)

function arcpart(f,j,a,b,q)
    j=mod1(j,length(f)); zs,ws=quadrature(q)
    dt=(knots(f)[j+1]-knots(f)[j])*(b-a)
    sum(ws[k]*norm(f(j,a+(b-a)*zs[k],Derivative(1))) for k in eachindex(zs))*dt
end

# Walk whole intervals, then solve within the boundary interval. No clamping to
# adjacent nodes. An unwrapped interval index identifies the two sides uniquely.
function arc_boundary(f,i,h,side,q,lengths)
    j=side==1 ? i : i-1; remaining=h; count=0
    while remaining>lengths[mod1(j,length(f))]
        remaining-=lengths[mod1(j,length(f))];j+=side;count+=1
        count<length(f)÷2 || error("Physical neighborhood wraps half the filament")
    end
    lo=0.;hi=1.; ell=lengths[mod1(j,length(f))]
    z=side==1 ? remaining/ell : 1-remaining/ell
    for k=1:35
        a,b=side==1 ? (0.,z) : (z,1.)
        err=arcpart(f,j,a,b,q)-remaining
        abs(err)<2e-13*max(1.,h) && return (j,z)
        if (side==1 && err>0) || (side==-1 && err<0);hi=z;else;lo=z;end
        jj=mod1(j,length(f))
        metric=(knots(f)[jj+1]-knots(f)[jj])*norm(f(jj,z,Derivative(1)))
        zn=z-err/(side*metric)
        z=lo<zn<hi ? zn : (lo+hi)/2
    end
    error("Arclength boundary did not converge")
end

function full_piece(f,j,a,b,x,q;panels=1)
    v=zero(x);psi=zero(x); b<=a && return v,psi
    j=mod1(j,length(f));zs,ws=quadrature(q)
    for panel=0:panels-1
        aa=a+(b-a)*panel/panels;bb=a+(b-a)*(panel+1)/panels
        dt=(knots(f)[j+1]-knots(f)[j])*(bb-aa)
        for k in eachindex(zs)
            z=aa+(bb-aa)*zs[k];r=x-f(j,z);r=r-BOX*round.(r/BOX)
            rr=norm(r);d=f(j,z,Derivative(1))*(dt*ws[k])
            v+=cross(d,r)/rr^3;psi+=d/rr
        end
    end
    v,psi
end

function node_correction(f,i,p,spec,lengths)
    q=spec.quad;h=spec.h;frac=p.shortrange.lia_segment_fraction
    @assert frac!==nothing
    jl,zl=arc_boundary(f,i,h,-1,q,lengths)
    jr,zr=arc_boundary(f,i,h,1,q,lengths)
    # A covers the native adjacent intervals and the requested physical region.
    ja=min(i-1,jl);jb=max(i,jr)
    # Every point in A lies within its path length of x; hence the complete
    # minimal-image kernel is present in the native Ewald short+long sum.
    leftreach=sum(lengths[mod1(j,length(f))] for j=ja:i-1)
    rightreach=sum(lengths[mod1(j,length(f))] for j=i:jb)
    @assert max(leftreach,rightreach)<BiotSavart.cutoff_distance(p.common.splitting)
    x=f[i];dv=zero(x);dp=zero(x)
    for j=ja:jb
        # Remove EXACTLY the quadrature used by the old field on A.
        a,b,oldq=if j==i-1
            (0.,1-frac,p.common.quad_near_singularity)
        elseif j==i
            (frac,1.,p.common.quad_near_singularity)
        else
            (0.,1.,p.common.quad)
        end
        v,w=full_piece(f,j,a,b,x,oldq);dv-=v;dp-=w
        # Reinsert A minus the physical neighborhood. The LIA region itself
        # receives no explicit integral. Boundary intervals may be partial.
        if j<=jl
            bnew=j==jl ? zl : 1.
            np=max(spec.panels,ceil(Int,bnew*lengths[mod1(j,length(f))]/(2h)))
            v,w=full_piece(f,j,0.,bnew,x,q;panels=np)
            dv+=v;dp+=w
        end
        if j>=jr
            anew=j==jr ? zr : 0.
            np=max(spec.panels,ceil(Int,(1-anew)*lengths[mod1(j,length(f))]/(2h)))
            v,w=full_piece(f,j,anew,1.,x,q;panels=np)
            dv+=v;dp+=w
        end
    end
    lm,lp=BiotSavart._compute_subsegment_lengths(f,i,p.common.quad,BiotSavart.lia_integration_limits(frac))
    d=f[i,Derivative(1)];dd=f[i,Derivative(2)];mu=norm(d)
    # New and old use the SAME fixed a and Delta; core logarithms cancel in
    # their difference. Streamfunction retains its native exp(1) cutoff ratio.
    logratio=log(h/sqrt(lm*lp))
    dv+=cross(d,dd)/mu^3*logratio;dp+=2d/mu*logratio
    pref=p.common.Γ/(4π)
    pref*dv,pref*dp
end

function correct_local!(fields,cache,fs,spec::PhysicalLocal)
    for (l,f) in enumerate(fs)
        lengths=[arcpart(f,j,0.,1.,spec.quad) for j in eachindex(f)]
        Threads.@threads for i in eachindex(f)
            v,w=node_correction(f,i,cache.params,spec,lengths)
            haskey(fields,:velocity) && (fields.velocity[l][i]+=v)
            haskey(fields,:streamfunction) && (fields.streamfunction[l][i]+=w)
        end
    end
    foreach(BiotSavart.fill_ghost_values!,fields)
    fields
end

function physical_fields(fs,p,spec)
    a=fresh_fields(fs,p)
    correct_local!((velocity=a.vs,streamfunction=a.psi),a.cache,fs,spec)
    a
end

# Independent shell implementation for targets whose physical region remains
# inside the two adjacent intervals; no subtraction of their full explicit terms.
function shell_reference(f,i,p,spec)
    q=spec.quad;h=spec.h;frac=p.shortrange.lia_segment_fraction
    lengths=[arcpart(f,j,0.,1.,q) for j in eachindex(f)]
    jl,zl=arc_boundary(f,i,h,-1,q,lengths);jr,zr=arc_boundary(f,i,h,1,q,lengths)
    @assert jl==i-1 && jr==i
    v=zero(f[i]);w=zero(f[i])
    for (j,a,b,sgn) in ((i-1,min(zl,1-frac),max(zl,1-frac),sign(zl-(1-frac))),
                          (i,min(zr,frac),max(zr,frac),sign(frac-zr)))
        vv,ww=full_piece(f,j,a,b,f[i],q;panels=8);v+=sgn*vv;w+=sgn*ww
    end
    lm=arcpart(f,i-1,1-frac,1.,q);lp=arcpart(f,i,0.,frac,q)
    d=f[i,Derivative(1)];dd=f[i,Derivative(2)];mu=norm(d)
    lr=log(h/sqrt(lm*lp))
    (v+cross(d,dd)/mu^3*lr)*GAMMA/(4π),(w+2d/mu*lr)*GAMMA/(4π)
end
