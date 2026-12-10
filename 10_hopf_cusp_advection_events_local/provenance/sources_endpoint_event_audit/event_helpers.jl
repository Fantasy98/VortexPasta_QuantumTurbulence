include("event_screen.jl")
function continuous_minimum(f,ta,tb)
    for iteration=1:40
        rr=f(ta)-f(tb);rr-=BOX*round.(rr/BOX)
        u=f(ta,Derivative(1));v=f(tb,Derivative(1));uu=f(ta,Derivative(2));vv=f(tb,Derivative(2))
        grad=[dot(rr,u),-dot(rr,v)];H=[dot(u,u)+dot(rr,uu) -dot(u,v);-dot(u,v) dot(v,v)-dot(rr,vv)]
        maximum(abs,grad)<1e-12 && break
        eigmin(Symmetric(H))>0 || return nothing
        step=H\grad;maximum(abs,step)<.2 || return nothing
        scale=1.
        while scale>2.0^-20
            r=f(ta-scale*step[1])-f(tb-scale*step[2]);r-=BOX*round.(r/BOX)
            sum(abs2,r)<=sum(abs2,rr) && break
            scale/=2
        end
        ta-=scale*step[1];tb-=scale*step[2]
    end
    a=knots(f)[1];b=knots(f)[length(f)+1];period=b-a
    ta=mod(ta-a,period)+a;tb=mod(tb-a,period)+a
    rr=f(ta)-f(tb);rr-=BOX*round.(rr/BOX);u=f(ta,Derivative(1));v=f(tb,Derivative(1))
    H=[dot(u,u)+dot(rr,f(ta,Derivative(2))) -dot(u,v);-dot(u,v) dot(v,v)-dot(rr,f(tb,Derivative(2)))]
    residual=max(abs(dot(rr,u)),abs(dot(rr,v)));mineig=eigmin(Symmetric(H))
    residual<1e-8 && mineig>0 || return nothing
    (;ta,tb,distance=norm(rr),residual,mineig,cosine=dot(u,v)/(norm(u)*norm(v)))
end
function confirm_events(fs,a,seeds;screen=true)
    f=only(fs);candidate_pairs=copy(seeds)
    screen_result=(;distance=NaN,relevant=0,near=0,approachmin=NaN)
    if screen
        io=IOBuffer();screen_result=event_monitor(fs,a.vs;factor=8,candidates_io=io)
        txt=String(take!(io))
        for line in split(txt,'\n';keepempty=false)
            row=parse.(Float64,split(line,','));i=Int(row[2]);j=Int(row[4])
            push!(candidate_pairs,((1-row[3])*knots(f)[i]+row[3]*knots(f)[i+1],(1-row[5])*knots(f)[j]+row[5]*knots(f)[j+1]))
        end
    end
    minima=Any[]
    for (ta,tb) in candidate_pairs
        m=continuous_minimum(f,ta,tb);m===nothing && continue
        any(min(abs(m.ta-q.ta)+abs(m.tb-q.tb),abs(m.ta-q.tb)+abs(m.tb-q.ta))<1e-5 for q in minima) && continue
        push!(minima,m)
    end
    results=Dict{String,Any}[]
    if !isempty(minima)
        times=vcat([[m.ta,m.tb] for m in minima]...);dd=direct_targets(fs,times)
        vf=velocity_spline(f,a.vs[1])
        for (i,m) in enumerate(minima)
            rr=f(m.ta)-f(m.tb);rr-=BOX*round.(rr/BOX)
            direct=dot(rr,dd.velocities[2i-1]-dd.velocities[2i]);interp=dot(rr,vf(m.ta)-vf(m.tb))
            push!(results,Dict("parameter_a"=>m.ta,"parameter_b"=>m.tb,"distance"=>m.distance,"distance_core_radii"=>m.distance/CORE,"direct_approach_dot"=>direct,"direct_distance_rate"=>direct/m.distance,"interpolated_approach_dot"=>interp,"tangent_cosine"=>m.cosine,"stationarity_residual"=>m.residual,"hessian_min_eigenvalue"=>m.mineig,"guard"=>m.distance<.06 && direct< -1e-8,"target_insertion_shape_error"=>dd.shape_error[1]))
        end
    end
    (;minima=results,screen=Dict(string(k)=>v for (k,v) in pairs(screen_result)))
end
