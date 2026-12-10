# Study-local runtime instrumentation. Installed package remains unchanged.
@eval VortexPasta.Reconnections begin
function _reconnect_from_cache_serial!(cache::ReconnectFastCache)
    (; crit, cl, nodes, velocities, node_prev, node_next, Ls,) = cache
    @assert crit.nthreads == 1
    reconnection_count = Ref(0)
    reconnection_length_loss = Ref(zero(number_type(nodes)))
    CellLists.foreach_pair(cl, nodes; folded = Val(true)) do x⃗, i, j
        info = should_reconnect(crit, nodes, velocities, i, j; Ls, node_prev, node_next)
        info === nothing && return
        (; is, js, length_before, length_after) = info
        i⁻, i⁺ = is
        j⁻, j⁺ = js
        reconnection_count[] += 1
        reconnection_length_loss[] += length_before - length_after
        Main.record_event(nodes, is, js, Ls, length_before, length_after)
        # Reconnect i⁻ -> j⁺ and j⁻ -> i⁺
        @inbounds begin
            node_next[i⁻] = j⁺
            node_prev[j⁺] = i⁻
            node_next[j⁻] = i⁺
            node_prev[i⁺] = j⁻
        end
    end
    (; reconnection_count = reconnection_count[], reconnection_length_loss = reconnection_length_loss[],)
end


end

@eval VortexPasta.Timestepping begin
function after_advection!(iter::VortexFilamentSolver)
    (; fs, prob, nstep, refinement, fold_periodic, stats, to) = iter
    before = deepcopy(fs)
    oldrec = stats.reconnection_count
    if nstep % iter.step_reconnect == 0
        # Perform reconnections, possibly changing the number of filaments.
        @timeit to "Reconnect" rec = reconnect!(iter)
        @debug lazy"Number of reconnections: $(rec.reconnection_count)"
        stats.reconnection_count += rec.reconnection_count
        stats.reconnection_length_loss += rec.reconnection_length_loss
        stats.filaments_removed_count += rec.filaments_removed_count
        stats.filaments_removed_length += rec.filaments_removed_length
        stats.reconnection_passes += rec.npasses
    end
    event = stats.reconnection_count != oldrec
    if event
        Main.audit_state(iter, before, "advected")
        Main.audit_state(iter, fs, "reconnected")
    end
    if nstep % iter.step_refinement == 0
        L_fold = periods(prob.p)  # box size (periodicity)
        fields = fields_to_resize(iter)
        @timeit to "Fold and refine" let
            ℓ_lost = if refinement isa Main.BoundedCurvature
                Main.refine_curvature_stages!(iter,fields,event)
            else
                fold_and_refine!(fs, fields; L_fold, refinement, fold_periodic)
            end
            stats.refinement_length_loss += ℓ_lost
        end
    end
    event && Main.audit_state(iter, fs, "refined")
    nothing
end


end

# Installed distance-method pass with read-only accepted-event hooks.
@eval VortexPasta.Reconnections begin
function _reconnect_pass!(callback::F, ret_base, cache::ReconnectBasedOnDistanceCache, fs, vs; to) where {F <: Function}
    @timeit to "find reconnection pairs" begin
        to_reconnect = find_reconnection_pairs!(cache, fs, vs; to)
    end
    if isempty(to_reconnect)
        ret = @set ret_base.npasses += 1
        return ret
    end
    (; reconnection_count, reconnection_length_loss, filaments_removed_count, filaments_removed_length,) = ret_base
    Nf = length(fs)
    invalidated_filaments = falses(Nf)  # if invalidated_filaments[i] is true, it means fs[i] can no longer be reconnected
    @timeit to "reconnect pairs" for reconnect_info ∈ to_reconnect
        (; candidate, info,) = reconnect_info
        (; a, b, filament_idx_a, filament_idx_b,) = candidate
        @timeit to "reconnect" if filament_idx_a === filament_idx_b
            if invalidated_filaments[filament_idx_a]
                continue  # don't reconnect this filament if it was already reconnected earlier
            end
            # Reconnect filament with itself => split filament into two
            @assert a.i ≠ b.i
            Main.record_distance_event(a, b, info)
            nremoved, Lremoved = reconnect_with_itself!(callback, fs, a.f, a.i, b.i, info)
            filaments_removed_count += nremoved
            filaments_removed_length += Lremoved
            invalidated_filaments[filament_idx_a] = true
        else
            # Reconnect two different filaments => merge them into one
            if invalidated_filaments[filament_idx_a] || invalidated_filaments[filament_idx_b]
                continue  # don't reconnect if one of these filaments was already reconnected earlier
            end
            Main.record_distance_event(a, b, info)
            reconnect_with_other!(callback, fs, a.f, b.f, a.i, b.i, info)
            invalidated_filaments[filament_idx_a] = true
            invalidated_filaments[filament_idx_b] = true
        end
        reconnection_length_loss += info.length_before - info.length_after
        reconnection_count += 1
    end
    (;
        reconnection_count,
        reconnection_length_loss,
        filaments_removed_count,
        filaments_removed_length,
        npasses = ret_base.npasses + 1,
    ) :: typeof(ret_base)
end


end
