# Diagnostic-return copy of installed should_reconnect. Cross-checked against installed result for every tested pair.
@eval VortexPasta.Reconnections begin
function audit_fast_gate(crit::ReconnectFast, nodes, velocities, i, j; Ls, node_prev, node_next)
    metrics=Dict{String,Any}()
    ret(gate, info=nothing)=(;gate,info,metrics)
    (; use_velocity, dist_sq, cos_max, decrease_length,) = crit

    # Check that we're not trying to reconnect the same or neighbouring points.
    i == j && return ret("same_node")
    @inbounds let i_next = i, j_next = j
        for _ in 1:2
            i_next = node_next[i_next]
            j == i_next && return ret("neighbour")
            j_next = node_next[j_next]
            i == j_next && return ret("neighbour")
        end
    end

    Lhs = map(L -> L / 2, Ls)
    x⃗ = @inbounds nodes[i]
    y⃗ = @inbounds nodes[j]
    d⃗ = Filaments.deperiodise_separation_folded(x⃗ - y⃗, Ls, Lhs)
    d² = sum(abs2, d⃗)

    metrics["node_distance"]=sqrt(d²)
    if d² > dist_sq
        return ret("node_distance")
    end

    if use_velocity
        # TODO: should we rather use the estimated _segment_ velocity? (=> average of velocity at points x⃗⁻ and x⃗⁺)
        v⃗_x = @inbounds velocities[i]
        v⃗_y = @inbounds velocities[j]
        v_d = d⃗ ⋅ (v⃗_x - v⃗_y)  # separation velocity (should be divided by |d⃗| = sqrt(d²), but we only care about the sign)
        metrics["approach_dot"]=v_d
        if v_d > 0  # they're getting away from each other
            return ret("approach")  # don't reconnect them
        end
    end

    # Determine best segment to reconnect.
    # For this, we want to find the nearest pair of segments containing points (i, j).
    # There are 2×2 = 4 possible combinations.
    #
    # We use deperiodise_separation_folded just in case we're at the start or the end of an
    # infinite filament with non-zero end-to-end offset (i.e. an unclosed filament).
    # We could avoid this if we included points `begin - 1` and `end + 1` in the `nodes` vector
    # (but this might introduce other complications).
    i_prev, i_next = node_prev[i], node_next[i]
    j_prev, j_next = node_prev[j], node_next[j]
    x⃗_prev = x⃗ + Filaments.deperiodise_separation_folded(nodes[i_prev] - x⃗, Ls, Lhs)  # this is usually just nodes[i_prev]
    x⃗_next = x⃗ + Filaments.deperiodise_separation_folded(nodes[i_next] - x⃗, Ls, Lhs)
    y⃗_prev = y⃗ + Filaments.deperiodise_separation_folded(nodes[j_prev] - y⃗, Ls, Lhs)
    y⃗_next = y⃗ + Filaments.deperiodise_separation_folded(nodes[j_next] - y⃗, Ls, Lhs)

    # Segment midpoints
    x⃗_mid_prev = (x⃗_prev + x⃗) ./ 2
    x⃗_mid_next = (x⃗ + x⃗_next) ./ 2
    y⃗_mid_prev = (y⃗_prev + y⃗) ./ 2
    y⃗_mid_next = (y⃗ + y⃗_next) ./ 2

    # Four possible segment combinations
    cases = (
        (
            (i_prev, i, x⃗_prev, x⃗, x⃗_mid_prev),
            (j_prev, j, y⃗_prev, y⃗, y⃗_mid_prev),
        ),
        (
            (i_prev, i, x⃗_prev, x⃗, x⃗_mid_prev),
            (j, j_next, y⃗, y⃗_next, y⃗_mid_next),
        ),
        (
            (i, i_next, x⃗, x⃗_next, x⃗_mid_next),
            (j_prev, j, y⃗_prev, y⃗, y⃗_mid_prev),
        ),
        (
            (i, i_next, x⃗, x⃗_next, x⃗_mid_next),
            (j, j_next, y⃗, y⃗_next, y⃗_mid_next),
        ),
    )

    d²_seg_min = oftype(d², Inf)  # minimum distance between segment midpoints
    ncase_best = 0

    for (ncase, case) in pairs(cases)
        px, py = case
        x⃗_mid = px[5]
        y⃗_mid = py[5]
        # Note: points x⃗_prev, x⃗_next, x⃗_mid, etc... are not necessarily in the main
        # periodic box, so we can't use deperiodise_separation_folded.
        d⃗_seg = Filaments.deperiodise_separation(x⃗_mid - y⃗_mid, Ls, Lhs)
        d²_seg = sum(abs2, d⃗_seg)
        if d²_seg < d²_seg_min
            ncase_best = ncase
            d²_seg_min = d²_seg
        end
    end

    case_best = @inbounds cases[ncase_best]
    i⁻, i⁺, x⃗⁻, x⃗⁺, _ = case_best[1]
    j⁻, j⁺, y⃗⁻, y⃗⁺, _ = case_best[2]

    # Separation of segments after reconnection.
    # Often, of these two is exactly equal to the d² computed above.
    δa² = sum(abs2, Filaments.deperiodise_separation(y⃗⁺ - x⃗⁻, Ls, Lhs))
    δb² = sum(abs2, Filaments.deperiodise_separation(x⃗⁺ - y⃗⁻, Ls, Lhs))
    metrics["selected_indices"]=[i⁻,i⁺,j⁻,j⁺]
    if min(δa², δb²) < d²
        # If one of the distances is smaller than d, it means that the original (i, j)
        # pair is not the minimum distance between nodes, and there might be a better
        # reconnection candidate within neighbouring segments. So we stop here and keep
        # looking for other candidates.
        return ret("closer_endpoint")
    end

    δa = sqrt(δa²)
    δb = sqrt(δb²)

    # Separation of segments to be reconnected (with the right orientation)
    δx⃗ = x⃗⁺ - x⃗⁻  # no need to deperiodise this one, it's already done
    δy⃗ = y⃗⁺ - y⃗⁻
    δx = norm(δx⃗)
    δy = norm(δy⃗)

    length_before = δx + δy
    length_after = δa + δb
    metrics["length_before"]=length_before;metrics["length_after"]=length_after
    metrics["cos_angle"]=(δx⃗ ⋅ δy⃗)/(δx*δy)
    if decrease_length && length_after > length_before
        return ret("length")
    end

    info = (;
        length_before, length_after,
        is = (i⁻, i⁺),
        js = (j⁻, j⁺),
    )

    xy = δx⃗ ⋅ δy⃗
    xy < 0 && return ret("accepted",info)  # always reconnect antiparallel vortices

    cos_xy = xy / (δx * δy)

    if cos_xy < cos_max
        ret("accepted",info)
    else
        ret("angle")
    end
end


end
