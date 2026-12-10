# Baseline; curvature implementation is added and checked before that experiment.
function make_refinement(input,hmin,hmax)
    input["refinement_policy"]=="segment" || error("unimplemented refinement policy")
    RefineBasedOnSegmentLength(hmin,hmax)
end
