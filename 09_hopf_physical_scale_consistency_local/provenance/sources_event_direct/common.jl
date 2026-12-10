# Reuse the preserved geometry/helpers without executing the old driver.
include(joinpath(@__DIR__, "..", "04_helicity_64_three_cases", "hopf_link.jl"))
using DelimitedFiles, Serialization
const STUDY = @__DIR__
const FFTW_LOCAL = BiotSavart.FFTW
# NonuniformFFTs 0.9.7 sets FFTW threads to Threads.nthreads() when its
# blocked CPU plan is constructed. Explicitly adopt and verify that policy.
FFTW_LOCAL.set_num_threads(Threads.nthreads())
@assert VERSION == v"1.13.1"
@assert pkgversion(VortexPasta) == v"0.34.19"
@assert abspath(Base.active_project()) == joinpath(ROOT,"Project.toml")
@assert bytes2hex(sha256(read(joinpath(ROOT,"Manifest.toml")))) == "5a650febf8e19a047a6f9311ca4b6dd5b10276a9306461e7654c8ba42d80a38d"
@assert !isdefined(BiotSavart,:autotune)
function identity()
    Dict("julia"=>string(VERSION),"VortexPasta"=>string(pkgversion(VortexPasta)),
        "project"=>Base.active_project(),"manifest_sha256"=>bytes2hex(sha256(read(joinpath(ROOT,"Manifest.toml")))) ,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "fftw_threads"=>FFTW_LOCAL.get_num_threads(),"fftw_version"=>string(FFTW_LOCAL.version),
        "fftw_runtime_version"=>string(FFTW_LOCAL.get_version()),"fftw_provider"=>string(FFTW_LOCAL.fftw_provider),
        "fftw_thread_policy"=>"blocked CPU NUFFT planning sets FFTW threads to Julia worker count",
        "package_source"=>pathof(VortexPasta))
end
function stopped()
    isfile(get(ENV,"STUDY_STOP_FILE","/nonexistent")) || time()>parse(Float64,get(ENV,"STUDY_DEADLINE","Inf"))
end
function initial_n(n)
    n == 64 && return initial_curves()
    first=define_curve(Ring();scale=RADIUS,translate=(π-RADIUS/2,π,π),orientation=1)
    rot=[1.0 0.0 0.0; 0.0 0.0 -1.0; 0.0 1.0 0.0]
    second=define_curve(Ring();scale=RADIUS,rotate=rot,translate=(π+RADIUS/2,π,π),orientation=1)
    [arclength_filament(first,n),arclength_filament(second,n)]
end
function read_curves(file)
    endswith(file,".jls") && return deserialize(file)
    endswith(file,".vtkhdf") && return load_checkpoint(file,Float64,QuinticSplineMethod()).fs
    data=readdlm(file,',',Float64;skipstart=1)
    [Filaments.init(ClosedFilament,[Vec3(row[3:5]) for row in eachrow(data[data[:,1].==i,:])],QuinticSplineMethod()) for i in unique(data[:,1])]
end
function kbparams(mesh=32;rtol=1e-8,q=10,qnear=q,frac=0.2,support=6,kernel="KB")
    Ls=(BOX,BOX,BOX); Ns=(mesh,mesh,mesh)
    splitting=kernel=="KB" ? KaiserBesselSplitting(;Ls,Ns,rtol) :
        GaussianSplitting(;Ls,Ns,α=(mesh-1)/(4*5.0),rcut=5.0/((mesh-1)/(4*5.0)))
    backend_short=CellListsBackend(CPU(),2)
    @assert BiotSavart.cutoff_distance(splitting)<=BiotSavart.max_cutoff_distance(backend_short,BOX)
    ParamsBiotSavart(;Γ=GAMMA,a=CORE,Δ=DELTA,splitting,backend_short,
      backend_long=NonuniformFFTsBackend(CPU();σ=1.5,m=HalfSupport(support)),
      quadrature=GaussLegendre(q),quadrature_near_singularity=GaussLegendre(qnear),lia_segment_fraction=frac)
end
function fresh_fields(fs,p)
    cache=BiotSavart.init_cache(p)
    @assert FFTW_LOCAL.get_num_threads()==Threads.nthreads()
    vs=map(similar∘nodes,fs);psi=map(similar∘nodes,fs)
    BiotSavart.compute_on_nodes!((velocity=vs,streamfunction=psi),cache,fs)
    (;vs,psi,cache)
end
function field_diagnostics(fs,vs,psi,p;q=10)
    quad=GaussLegendre(q)
    (H=Diagnostics.helicity(fs,vs,p;quad)/GAMMA^2,
     E=Diagnostics.kinetic_energy(fs,psi,p;quad),L=Diagnostics.filament_length(fs;quad))
end
