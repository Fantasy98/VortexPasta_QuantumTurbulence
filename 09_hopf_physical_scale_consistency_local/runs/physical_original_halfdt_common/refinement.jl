# Local wrapper around installed criteria; no changes to installed package files.
# Installed curvature bounds only gate curvature-driven actions; they do not force
# long straight segments to split. Explicit hmax insertion closes that gap.
struct BoundedCurvature <: Filaments.RefinementCriterion
    curvature::RefineBasedOnCurvature
    floor::Float64
    ceiling::Float64
    passes::Int
    floor_only::Bool
end
BoundedCurvature(c,f,h,p)=BoundedCurvature(c,f,h,p,false)
struct CurvaturePhase <: Filaments.RefinementCriterion
    base::BoundedCurvature
    phase::Symbol
end
const REFINE_ADDED=Threads.Atomic{Int}(0)
const REFINE_REMOVED=Threads.Atomic{Int}(0)
function Filaments._refinement_action(phase::CurvaturePhase,f::Filaments.AbstractFilament,i::Integer)
    c=phase.base;ell=norm(f[i+1]-f[i]);ell2=ell^2
    _,action=Filaments._refinement_action(c.curvature,f,i)
    # Check the actual candidate child chords, including off-node curvature.
    mid=f(i,0.5)
    can_insert=min(norm(mid-f[i]),norm(f[i+1]-mid))>=c.floor
    k=max(f[i,CurvatureScalar()],f[i+1,CurvatureScalar()],f(i,0.25,CurvatureScalar()),f(i,0.5,CurvatureScalar()),f(i,0.75,CurvatureScalar()))
    if phase.phase===:insert
        insert=can_insert && (ell>c.ceiling || k*ell>c.curvature.ρℓ_max)
        return ell2, insert ? Filaments.REFINEMENT_INSERT : Filaments.REFINEMENT_DO_NOTHING
    end
    # Removal is limited to the installed low-curvature hysteresis condition,
    # with an extra merged-chord ceiling. No curvature-based smoothing.
    merged=norm(f[i+1]-f[i-1])
    if c.floor_only
        kmerge=maximum(f(j,z,CurvatureScalar()) for j in (i-1,i) for z in (0.,0.25,0.5,0.75,1.))
        remove=ell<c.floor && merged<=c.ceiling && kmerge*merged<=0.8c.curvature.ρℓ_max
    else
        remove=action==Filaments.REFINEMENT_REMOVE && merged<=c.ceiling
    end
    return ell2, remove ? Filaments.REFINEMENT_REMOVE : Filaments.REFINEMENT_DO_NOTHING
end
function Filaments.refine!(f::Filaments.AbstractFilament,c::BoundedCurvature)
    na=0;nr=0;loss=0.0
    # Coarsening has its own budget and occurs only once per invocation.
    a,r,l=Filaments.refine!(f,CurvaturePhase(c,:remove));na+=a;nr+=r;loss+=l
    for pass=1:c.passes
        a,r,l=Filaments.refine!(f,CurvaturePhase(c,:insert));na+=a;nr+=r;loss+=l
        a==0 && break
        length(f)>=1000 && break
    end
    Threads.atomic_add!(REFINE_ADDED,na);Threads.atomic_add!(REFINE_REMOVED,nr)
    na,nr,loss
end
function make_refinement(input,hmin,hmax)
    if input["refinement_policy"]=="segment"
        return RefineBasedOnSegmentLength(hmin,hmax)
    elseif input["refinement_policy"] in ("curvature","curvature_floor")
        floor=input["curvature_spacing_floor"]
        c=RefineBasedOnCurvature(input["curvature_target"],input["curvature_hysteresis"];ℓ_min=floor,ℓ_max=hmax)
        return BoundedCurvature(c,floor,hmax,input["curvature_passes"],input["refinement_policy"]=="curvature_floor")
    end
    error("unknown refinement policy")
end
# Use a single controlled invocation, avoiding the generic extra coarsening pass.
function VortexPasta.Timestepping.refine!(f::Filaments.AbstractFilament,c::BoundedCurvature)
    a,r,l=Filaments.refine!(f,c)
    (a+r>0 ? 1 : 0),l
end

# Serial phases make insertion/coarsening operation budgets separately measurable.
# The native solver's field-resizing contract is preserved.
function refine_curvature_stages!(iter,fields,event)
    fs=iter.fs;c=iter.refinement;loss=0.0
    for phase in (:remove,:insert)
        before=deepcopy(fs);na=0;nr=0;phase_loss=0.0
        passes=phase===:insert ? c.passes : 1
        for pass=1:passes
            added=0
            for f in fs
                criterion=CurvaturePhase(c,phase)
                actions=Filaments._nodes_to_refine!(f,criterion)
                if sum(length,fs)+actions.n_add-actions.n_rem>1024
                    continue  # leave a measured residual; outer solver guard stays active
                end
                a,r,l=Filaments.refine!(f,criterion)
                na+=a;nr+=r;added+=a;phase_loss+=l
            end
            added==0 && break
        end
        if na+nr>0
            label=phase===:remove ? "coarsening" : "insertion"
            audit_state(iter,before,label*"_before";save=false)
            audit_state(iter,fs,label*"_after";save=false)
            open(joinpath(RUN_DIR[],"refinement_actions.csv"),"a") do io
                println(io,join((iter.t,iter.t+iter.dt,iter.nstep,label,na,nr,phase_loss,sum(length,fs)),','))
            end
        end
        loss+=phase_loss
    end
    for (i,f) in enumerate(fs),vec in fields
        resize!(vec[i],length(f))
    end
    loss
end
