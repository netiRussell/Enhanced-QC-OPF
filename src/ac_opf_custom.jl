# Adapted from PowerModelsAnnex.jl/src/model/opf.jl.
# Copyright (c) 2016, Los Alamos National Security, LLC.
# See ../LICENSE for the upstream license and notices.

using JuMP
import PowerModels

"""Build a single-network AC OPF model with quadratic generation costs."""
function build_ac_opf_custom(data::Dict{String,Any}, model=Model())
    @assert !haskey(data, "multinetwork")
    @assert !haskey(data, "conductors")

    PowerModels.standardize_cost_terms!(data, order=2)
    # Adjusted reference
    ref_all = PowerModels.build_ref(data)
    ref = ref_all[:it][PowerModels.pm_it_sym][:nw][PowerModels.nw_id_default]

    @variable(model, va[i in keys(ref[:bus])])
    @variable(model, ref[:bus][i]["vmin"] <= vm[i in keys(ref[:bus])] <= ref[:bus][i]["vmax"], start=1.0)

    @variable(model, ref[:gen][i]["pmin"] <= pg[i in keys(ref[:gen])] <= ref[:gen][i]["pmax"])
    @variable(model, ref[:gen][i]["qmin"] <= qg[i in keys(ref[:gen])] <= ref[:gen][i]["qmax"])

    @variable(model, -Inf <= p[(l,i,j) in ref[:arcs]] <= Inf)
    @variable(model, -Inf <= q[(l,i,j) in ref[:arcs]] <= Inf)
    for arc in ref[:arcs]
        (l,i,j) = arc
        branch = ref[:branch][l]
        if haskey(branch, "rate_a")
            JuMP.set_lower_bound(p[arc], -branch["rate_a"])
            JuMP.set_upper_bound(p[arc],  branch["rate_a"])
            JuMP.set_lower_bound(q[arc], -branch["rate_a"])
            JuMP.set_upper_bound(q[arc],  branch["rate_a"])
        end
    end

    @variable(model, p_dc[a in ref[:arcs_dc]])
    @variable(model, q_dc[a in ref[:arcs_dc]])

    for (l,dcline) in ref[:dcline]
        f_idx = (l, dcline["f_bus"], dcline["t_bus"])
        t_idx = (l, dcline["t_bus"], dcline["f_bus"])

        JuMP.set_lower_bound(p_dc[f_idx], dcline["pminf"])
        JuMP.set_upper_bound(p_dc[f_idx], dcline["pmaxf"])
        JuMP.set_lower_bound(q_dc[f_idx], dcline["qminf"])
        JuMP.set_upper_bound(q_dc[f_idx], dcline["qmaxf"])

        JuMP.set_lower_bound(p_dc[t_idx], dcline["pmint"])
        JuMP.set_upper_bound(p_dc[t_idx], dcline["pmaxt"])
        JuMP.set_lower_bound(q_dc[t_idx], dcline["qmint"])
        JuMP.set_upper_bound(q_dc[t_idx], dcline["qmaxt"])
    end

    from_idx = Dict(arc[1] => arc for arc in ref[:arcs_from_dc])
    @objective(model, Min,
        sum(gen["cost"][1]*pg[i]^2 + gen["cost"][2]*pg[i] + gen["cost"][3] for (i,gen) in ref[:gen]) +
        sum(dcline["cost"][1]*p_dc[from_idx[i]]^2 + dcline["cost"][2]*p_dc[from_idx[i]] + dcline["cost"][3] for (i,dcline) in ref[:dcline])
    )

    for (i,bus) in ref[:ref_buses]
        # Refrence Bus
        @constraint(model, va[i] == 0)
    end

    for (i,bus) in ref[:bus]
        bus_loads = [ref[:load][l] for l in ref[:bus_loads][i]]
        bus_shunts = [ref[:shunt][s] for s in ref[:bus_shunts][i]]

        # Bus KCL
        # Active and Reactive power balance
        @constraint(model,
            sum(p[a] for a in ref[:bus_arcs][i]) +
            sum(p_dc[a_dc] for a_dc in ref[:bus_arcs_dc][i]) ==
            sum(pg[g] for g in ref[:bus_gens][i]) -
            sum(load["pd"] for load in bus_loads) -
            sum(shunt["gs"] for shunt in bus_shunts)*vm[i]^2
        )

        @constraint(model,
            sum(q[a] for a in ref[:bus_arcs][i]) +
            sum(q_dc[a_dc] for a_dc in ref[:bus_arcs_dc][i]) ==
            sum(qg[g] for g in ref[:bus_gens][i]) -
            sum(load["qd"] for load in bus_loads) +
            sum(shunt["bs"] for shunt in bus_shunts)*vm[i]^2
        )
    end

    for (i,branch) in ref[:branch]
        f_idx = (i, branch["f_bus"], branch["t_bus"])
        t_idx = (i, branch["t_bus"], branch["f_bus"])

        p_fr = p[f_idx]
        q_fr = q[f_idx]
        p_to = p[t_idx]
        q_to = q[t_idx]

        vm_fr = vm[branch["f_bus"]]
        vm_to = vm[branch["t_bus"]]
        va_fr = va[branch["f_bus"]]
        va_to = va[branch["t_bus"]]

        # Line Flow
        g, b = PowerModels.calc_branch_y(branch)
        tr, ti = PowerModels.calc_branch_t(branch)
        g_fr = branch["g_fr"]
        b_fr = branch["b_fr"]
        g_to = branch["g_to"]
        b_to = branch["b_to"]
        tm = branch["tap"]^2

        # AC Line Flow Constraints
        @constraint(model, p_fr ==  (g+g_fr)/tm*vm_fr^2 + (-g*tr+b*ti)/tm*(vm_fr*vm_to*cos(va_fr-va_to)) + (-b*tr-g*ti)/tm*(vm_fr*vm_to*sin(va_fr-va_to)) )
        @constraint(model, q_fr == -(b+b_fr)/tm*vm_fr^2 - (-b*tr-g*ti)/tm*(vm_fr*vm_to*cos(va_fr-va_to)) + (-g*tr+b*ti)/tm*(vm_fr*vm_to*sin(va_fr-va_to)) )

        @constraint(model, p_to ==  (g+g_to)*vm_to^2 + (-g*tr-b*ti)/tm*(vm_to*vm_fr*cos(va_to-va_fr)) + (-b*tr+g*ti)/tm*(vm_to*vm_fr*sin(va_to-va_fr)) )
        @constraint(model, q_to == -(b+b_to)*vm_to^2 - (-b*tr+g*ti)/tm*(vm_to*vm_fr*cos(va_fr-va_to)) + (-g*tr-b*ti)/tm*(vm_to*vm_fr*sin(va_to-va_fr)) )

        # Phase Angle Difference Limit
        @constraint(model, va_fr - va_to <= branch["angmax"])
        @constraint(model, va_fr - va_to >= branch["angmin"])

        # Apparent Power Limit, From and To
        if haskey(branch, "rate_a")
            @constraint(model, p[f_idx]^2 + q[f_idx]^2 <= branch["rate_a"]^2)
            @constraint(model, p[t_idx]^2 + q[t_idx]^2 <= branch["rate_a"]^2)
        end
    end

    for (i,dcline) in ref[:dcline]
        # DC Line Flow Constraint
        f_idx = (i, dcline["f_bus"], dcline["t_bus"])
        t_idx = (i, dcline["t_bus"], dcline["f_bus"])

        @constraint(model, (1-dcline["loss1"])*p_dc[f_idx] + (p_dc[t_idx] - dcline["loss0"]) == 0)
    end

    return model
end

# Generator-free k-hop supernodes builder
# At each node, collect neighbors up to k hops from it as long as there are no generators
function build_khop_supernodes(ref; k::Int=1)
    if k < 0
        throw(ArgumentError("k must be zero or greater"))
    end

    supernodes = Dict{Int,Vector{Int}}()

    for center in keys(ref[:bus])
        # Skip buses that contain a generator
        if !isempty(ref[:bus_gens][center])
            continue
        end

        members = Set([center])
        current_layer = [center]

        for hop in 1:k
            next_layer = Int[]

            for bus in current_layer
                for arc in ref[:bus_arcs][bus]
                    neighbor = arc[3]

                    # If a bus has a generator, exclude this bus and stop the search at this branch
                    if !isempty(ref[:bus_gens][neighbor])
                        continue
                    end

                    if !(neighbor in members)
                        push!(members, neighbor)
                        push!(next_layer, neighbor)
                    end
                end
            end

            current_layer = next_layer

            if isempty(current_layer)
                break
            end
        end

        supernodes[center] = sort(collect(members))
    end

    return supernodes
end

"""
Given the JuMP model and the PowerModels network data structure,
Builds the QC-OPF formulation of the given data and returns the JuMP model
Implementation provided by @sidhant172
"""
function build_qc_opf_enhanced(data::Dict{String,Any}, model=Model(), k::Int=1)
    @assert !haskey(data, "multinetwork")
    @assert !haskey(data, "conductors")

    PowerModels.standardize_cost_terms!(data, order=2)
    # Adjusted reference
    ref_all = PowerModels.build_ref(data)
    ref = ref_all[:it][PowerModels.pm_it_sym][:nw][PowerModels.nw_id_default]

    # voltage angle and magnitude
    @variable(model, va[i in keys(ref[:bus])])
    @variable(model, ref[:bus][i]["vmin"] <= vm[i in keys(ref[:bus])] <= ref[:bus][i]["vmax"], start=1.0)

    # voltage squared
    @variable(model, ref[:bus][i]["vmin"]^2 <= w[i in keys(ref[:bus])] <= ref[:bus][i]["vmax"]^2, start=1.001)

    # voltage product
    wr_min, wr_max, wi_min, wi_max = PowerModels.ref_calc_voltage_product_bounds(ref[:buspairs])
    @variable(model, wr_min[bp] <= wr[bp in keys(ref[:buspairs])] <= wr_max[bp], start=1.0)
    @variable(model, wi_min[bp] <= wi[bp in keys(ref[:buspairs])] <= wi_max[bp])

    # voltage angle differences
    @variable(model, ref[:buspairs][bp]["angmin"] <= td[bp in keys(ref[:buspairs])]  <= ref[:buspairs][bp]["angmax"])

    # variable multipliers in lambda formulation
    @variable(model, 0 <= lambda_wr[bp in keys(ref[:buspairs]), 1:8] <= 1)
    @variable(model, 0 <= lambda_wi[bp in keys(ref[:buspairs]), 1:8] <= 1)


    # cosine variables

    # computing bounds for cosine variables
    cos_min = Dict([(bp, -Inf) for bp in keys(ref[:buspairs])])
    cos_max = Dict([(bp, Inf) for bp in keys(ref[:buspairs])])

    for (bp, buspair) in ref[:buspairs]
        angmin = buspair["angmin"]
        angmax = buspair["angmax"]
        if angmin >= 0
            cos_max[bp] = cos(angmin)
            cos_min[bp] = cos(angmax)
        end
        if angmax <= 0
            cos_max[bp] = cos(angmax)
            cos_min[bp] = cos(angmin)
        end
        if angmin < 0 && angmax > 0
            cos_max[bp] = 1.0
            cos_min[bp] = min(cos(angmin), cos(angmax))
        end
    end
    # end computing bounds for cosine variables

    # defining cosine variables
    @variable(model,  cos_min[bp] <= cs[bp in keys(ref[:buspairs])] <= cos_max[bp])

    # defining sine variables
    @variable(model, sin(ref[:buspairs][bp]["angmin"]) <= si[bp in keys(ref[:buspairs])] <=  sin(ref[:buspairs][bp]["angmax"]))

    # current magnitude squared
    # compute upper bound
    cm_ub = Dict()
    for (bp, buspair) in ref[:buspairs]
        if haskey(buspair, "rate_a")
            cm_ub[bp] = ((buspair["rate_a"]*buspair["tap"])/buspair["vm_fr_min"])^2
        else
            cm_ub[bp] = Inf
        end
    end
    # define current magnitude variable
    @variable(model, 0 <= cm[bp in keys(ref[:buspairs])] <= cm_ub[bp])


    # line flow variables
    @variable(model, -Inf <= p[(l,i,j) in ref[:arcs]] <= Inf)
    @variable(model, -Inf <= q[(l,i,j) in ref[:arcs]] <= Inf)
    for arc in ref[:arcs]
        (l,i,j) = arc
        branch = ref[:branch][l]
        if haskey(branch, "rate_a")
            JuMP.set_lower_bound(p[arc], -branch["rate_a"])
            JuMP.set_upper_bound(p[arc],  branch["rate_a"])
            JuMP.set_lower_bound(q[arc], -branch["rate_a"])
            JuMP.set_upper_bound(q[arc],  branch["rate_a"])
        end
    end


    # generation pg and qg
    @variable(model, ref[:gen][i]["pmin"] <= pg[i in keys(ref[:gen])] <= ref[:gen][i]["pmax"])
    @variable(model, ref[:gen][i]["qmin"] <= qg[i in keys(ref[:gen])] <= ref[:gen][i]["qmax"])

    # dc line flows
    @variable(model, p_dc[a in ref[:arcs_dc]])
    @variable(model, q_dc[a in ref[:arcs_dc]])

    for (l,dcline) in ref[:dcline]
        f_idx = (l, dcline["f_bus"], dcline["t_bus"])
        t_idx = (l, dcline["t_bus"], dcline["f_bus"])

        JuMP.set_lower_bound(p_dc[f_idx], dcline["pminf"])
        JuMP.set_upper_bound(p_dc[f_idx], dcline["pmaxf"])
        JuMP.set_lower_bound(q_dc[f_idx], dcline["qminf"])
        JuMP.set_upper_bound(q_dc[f_idx], dcline["qmaxf"])

        JuMP.set_lower_bound(p_dc[t_idx], dcline["pmint"])
        JuMP.set_upper_bound(p_dc[t_idx], dcline["pmaxt"])
        JuMP.set_lower_bound(q_dc[f_idx], dcline["qmint"])
        JuMP.set_upper_bound(q_dc[f_idx], dcline["qmaxt"])
    end

    # objective
    from_idx = Dict(arc[1] => arc for arc in ref[:arcs_from_dc])
    @objective(model, Min,
        sum(gen["cost"][1]*pg[i]^2 + gen["cost"][2]*pg[i] + gen["cost"][3] for (i,gen) in ref[:gen]) +
        sum(dcline["cost"][1]*p_dc[from_idx[i]]^2 + dcline["cost"][2]*p_dc[from_idx[i]] + dcline["cost"][3] for (i,dcline) in ref[:dcline])
    )



    #### beginning of constraints ####

    # relaxation of vm square
    for (i,bus) in ref[:bus]
        @constraint(model, w[i] >= vm[i]^2)
        @constraint(model, w[i] <= (bus["vmin"] + bus["vmax"])*vm[i] - bus["vmin"]*bus["vmax"])
    end

    # buspair voltage constraints
    for (bp, buspair) in ref[:buspairs]
        i,j = bp
        @constraint(model, va[i] - va[j] == td[bp])

        # relaxation sin
        ub = buspair["angmax"]
        lb = buspair["angmin"]
        max_ad = max(abs(lb),abs(ub))
        if lb < 0 && ub > 0
            @constraint(model, si[bp] <= cos(max_ad/2)*(td[bp] - max_ad/2) + sin(max_ad/2))
            @constraint(model, si[bp] >= cos(max_ad/2)*(td[bp] + max_ad/2) - sin(max_ad/2))
        end
        if ub <= 0
            @constraint(model, si[bp] <= (sin(lb) - sin(ub))/(lb-ub)*(td[bp] - lb) + sin(lb))
            @constraint(model, si[bp] >= cos(max_ad/2)*(td[bp] + max_ad/2) - sin(max_ad/2))
        end
        if lb >= 0
            @constraint(model, si[bp] <= cos(max_ad/2)*(td[bp] - max_ad/2) + sin(max_ad/2))
            @constraint(model, si[bp] >= (sin(lb) - sin(ub))/(lb-ub)*(td[bp] - lb) + sin(lb))
        end
        # end of relaxation sin

        # relaxation cos
        @constraint(model, cs[bp] <= 1 - (1-cos(max_ad))/(max_ad*max_ad)*(td[bp]^2))
        @constraint(model, cs[bp] >= (cos(lb) - cos(ub))/(lb-ub)*(td[bp] - lb) + cos(lb))
        # end of relaxation cos

        ##### relaxation trilinear wr
        val = [
            ref[:bus][i]["vmin"] * ref[:bus][j]["vmin"]
            ref[:bus][i]["vmin"] * ref[:bus][j]["vmin"]
            ref[:bus][i]["vmin"] * ref[:bus][j]["vmax"]
            ref[:bus][i]["vmin"] * ref[:bus][j]["vmax"]
            ref[:bus][i]["vmax"] * ref[:bus][j]["vmin"]
            ref[:bus][i]["vmax"] * ref[:bus][j]["vmin"]
            ref[:bus][i]["vmax"] * ref[:bus][j]["vmax"]
            ref[:bus][i]["vmax"] * ref[:bus][j]["vmax"]
        ]

        wr_val = val .* [cos_min[bp], cos_max[bp], cos_min[bp], cos_max[bp], cos_min[bp], cos_max[bp], cos_min[bp], cos_max[bp]]

        @constraint(model, wr[bp] == sum(wr_val[ii]*lambda_wr[bp,ii] for ii in 1:8))
        @constraint(model, vm[i] == (lambda_wr[bp,1] + lambda_wr[bp,2] + lambda_wr[bp,3] + lambda_wr[bp,4])*ref[:bus][i]["vmin"] +
                            (lambda_wr[bp,5] + lambda_wr[bp,6] + lambda_wr[bp,7] + lambda_wr[bp,8])*ref[:bus][i]["vmax"])
        @constraint(model, vm[j] == (lambda_wr[bp,1] + lambda_wr[bp,2] + lambda_wr[bp,5] + lambda_wr[bp,6])*ref[:bus][j]["vmin"] +
                            (lambda_wr[bp,3] + lambda_wr[bp,4] + lambda_wr[bp,7] + lambda_wr[bp,8])*ref[:bus][j]["vmax"])
        @constraint(model, cs[bp] == (lambda_wr[bp,1] + lambda_wr[bp,3] + lambda_wr[bp,5] + lambda_wr[bp,7])*cos_min[bp] +
                            (lambda_wr[bp,2] + lambda_wr[bp,4] + lambda_wr[bp,6] + lambda_wr[bp,8])*cos_max[bp])
        @constraint(model, sum(lambda_wr[bp,ii] for ii in 1:8) == 1)
        #### end of relaxation trilinear wr

        ##### relaxation trilinear wi
        sin_min = sin(buspair["angmin"])
        sin_max = sin(buspair["angmax"])
        wi_val = val .* [sin_min, sin_max, sin_min, sin_max, sin_min, sin_max, sin_min, sin_max]

        @constraint(model, wi[bp] == sum(wi_val[ii]*lambda_wi[bp,ii] for ii in 1:8))
        @constraint(model, vm[i] == (lambda_wi[bp,1] + lambda_wi[bp,2] + lambda_wi[bp,3] + lambda_wi[bp,4])*ref[:bus][i]["vmin"] +
                            (lambda_wi[bp,5] + lambda_wi[bp,6] + lambda_wi[bp,7] + lambda_wi[bp,8])*ref[:bus][i]["vmax"])
        @constraint(model, vm[j] == (lambda_wi[bp,1] + lambda_wi[bp,2] + lambda_wi[bp,5] + lambda_wi[bp,6])*ref[:bus][j]["vmin"] +
                            (lambda_wi[bp,3] + lambda_wi[bp,4] + lambda_wi[bp,7] + lambda_wi[bp,8])*ref[:bus][j]["vmax"])
        @constraint(model, si[bp] == (lambda_wi[bp,1] + lambda_wi[bp,3] + lambda_wi[bp,5] + lambda_wi[bp,7])*sin(buspair["angmin"]) +
                            (lambda_wi[bp,2] + lambda_wi[bp,4] + lambda_wi[bp,6] + lambda_wi[bp,8])*sin(buspair["angmax"]))
        @constraint(model, sum(lambda_wi[bp,ii] for ii in 1:8) == 1)
        #### end of relaxation trilinear wi

        # relaxation tighten vv - tying constraint
        @constraint(model, sum(lambda_wr[bp,ii]*val[ii] - lambda_wi[bp,ii]*val[ii] for ii in 1:8) == 0)
        # end of relaxation tighten vv

        vfub = buspair["vm_fr_max"]
        vflb = buspair["vm_fr_min"]
        vtub = buspair["vm_to_max"]
        vtlb = buspair["vm_to_min"]
        tdub = buspair["angmax"]
        tdlb = buspair["angmin"]

        phi = (tdub + tdlb)/2
        d   = (tdub - tdlb)/2

        sf = vflb + vfub
        st = vtlb + vtub

        # Voltage Product Relaxation Upperbound
        @constraint(model, sf*st*(cos(phi)*wr[bp] + sin(phi)*wi[bp]) - vtub*cos(d)*st*w[i] - vfub*cos(d)*sf*w[j] >=  vfub*vtub*cos(d)*(vflb*vtlb - vfub*vtub))
        @constraint(model, sf*st*(cos(phi)*wr[bp] + sin(phi)*wi[bp]) - vtlb*cos(d)*st*w[i] - vflb*cos(d)*sf*w[j] >= -vflb*vtlb*cos(d)*(vflb*vtlb - vfub*vtub))
    end

    # end of QC tri-form voltage constraint
    # end of voltage constraints


   for (i,branch) in ref[:branch]
        bp = (branch["f_bus"], branch["t_bus"])
        buspair = ref[:buspairs][bp]
        tm = branch["tap"]

        # to prevent this constraint from being posted on multiple parallel branches
        if buspair["branch"] == i
            # extract quantities
            g, b = PowerModels.calc_branch_y(branch)
            tr, ti = PowerModels.calc_branch_t(branch)
            g_fr = branch["g_fr"]
            b_fr = branch["b_fr"]


            # extract variables
            p_fr = p[(i,branch["f_bus"],branch["t_bus"])]
            q_fr = q[(i,branch["f_bus"],branch["t_bus"])]
            w_fr = w[branch["f_bus"]]
            w_to = w[branch["t_bus"]]

            @constraint(model, p_fr^2 + q_fr^2 <= w_fr/tm^2*cm[bp])

            ym_sh_sqr = g_fr^2 + b_fr^2

            @constraint(model, cm[bp] == (g^2 + b^2)*(w_fr/tm^2 + w_to - 2*(tr*wr[bp] + ti*wi[bp])/tm^2) - ym_sh_sqr*(w_fr/tm^2) + 2*(g_fr*p_fr - b_fr*q_fr))
        end
    end

    # constraint theta ref
    for i in keys(ref[:ref_buses])
        @constraint(model, va[i] == 0)
    end

    # constraint KCL shunt
    for (i,bus) in ref[:bus]
        # Bus KCL
        gs = 0.0
        bs = 0.0
        if length(ref[:bus_shunts][i]) > 0
            shunt_num = ref[:bus_shunts][i][1]
            gs = ref[:shunt][shunt_num]["gs"]
            bs = ref[:shunt][shunt_num]["bs"]
        end

        @constraint(model,
            sum(p[a] for a in ref[:bus_arcs][i]) +
            sum(p_dc[a_dc] for a_dc in ref[:bus_arcs_dc][i]) ==
            sum(pg[g] for g in ref[:bus_gens][i]) - sum(load["pd"] for (l,load) in ref[:load] if load["load_bus"]==i)  - gs*w[i]
        )
        @constraint(model,
            sum(q[a] for a in ref[:bus_arcs][i]) +
            sum(q_dc[a_dc] for a_dc in ref[:bus_arcs_dc][i]) ==
            sum(qg[g] for g in ref[:bus_gens][i]) - sum(load["qd"] for (l,load) in ref[:load] if load["load_bus"]==i) + bs*w[i]
        )
    end


    # ohms laws, voltage angle difference limits
    for (i,branch) in ref[:branch]
        f_idx = (i, branch["f_bus"], branch["t_bus"])
        t_idx = (i, branch["t_bus"], branch["f_bus"])
        bp_idx = (branch["f_bus"], branch["t_bus"])

        p_fr = p[f_idx]
        q_fr = q[f_idx]
        p_to = p[t_idx]
        q_to = q[t_idx]

        w_fr = w[branch["f_bus"]]
        w_to = w[branch["t_bus"]]
        wr_br = wr[bp_idx]
        wi_br = wi[bp_idx]

        # Line Flow
        g, b = PowerModels.calc_branch_y(branch)
        tr, ti = PowerModels.calc_branch_t(branch)
        g_fr = branch["g_fr"]
        g_to = branch["g_to"]
        b_fr = branch["b_fr"]
        b_to = branch["b_to"]
        tm = branch["tap"]

        # AC Line Flow Constraints
        @constraint(model, p_fr ==  (g+g_fr)/tm^2*w_fr + (-g*tr+b*ti)/tm^2*wr_br + (-b*tr-g*ti)/tm^2*wi_br )
        @constraint(model, q_fr == -(b+b_fr)/tm^2*w_fr - (-b*tr-g*ti)/tm^2*wr_br + (-g*tr+b*ti)/tm^2*wi_br )

        @constraint(model, p_to ==  (g+g_to)*w_to + (-g*tr-b*ti)/tm^2*wr_br + (-b*tr+g*ti)/tm^2*-wi_br )
        @constraint(model, q_to == -(b+b_to)*w_to - (-b*tr+g*ti)/tm^2*wr_br + (-g*tr-b*ti)/tm^2*-wi_br )

        # Phase Angle Difference Limit
        @constraint(model, wi_br <= tan(branch["angmax"])*wr_br)
        @constraint(model, wi_br >= tan(branch["angmin"])*wr_br)

        # Apparent Power Limit, From and To
        if haskey(branch, "rate_a")
            @constraint(model, p[f_idx]^2 + q[f_idx]^2 <= branch["rate_a"]^2)
            @constraint(model, p[t_idx]^2 + q[t_idx]^2 <= branch["rate_a"]^2)
        end

    end

    # DC line constraints
    for (i,dcline) in ref[:dcline]
        # DC Line Flow Constraint
        f_idx = (i, dcline["f_bus"], dcline["t_bus"])
        t_idx = (i, dcline["t_bus"], dcline["f_bus"])

        @constraint(model, (1-dcline["loss1"])*p_dc[f_idx] + (p_dc[t_idx] - dcline["loss0"]) == 0)
    end
    
    # -- Custom constraint :Injected power at a supernode <= Sum of all incoming / outgoing power --
    # Generate overlapping supernodes (At every node, go up to k hops)
    supernodes = build_khop_supernodes(ref; k=k)
    model.ext[:supernodes] = supernodes
    # Define the power-balance constraint at each supernode
    # supernode is a Dict: center bus => {IDs of connected buses}
    for (center, buses) in supernodes
        Pg_s = Pd_s = 0

        # All the Generator and Load component(not buses) IDs within the supernode
        gen_ids = unique([g for b in buses for g in ref[:bus_gens][b]])
        load_ids = unique([l for b in buses for l in ref[:bus_loads][b]])

        # All the shunt compent(not buses) IDs within the supernode
        shunt_ids = unique([s for b in buses for s in ref[:bus_shunts][b]])

        # Total generated active power (expression because pg[...] is optimized)
        Pg_s = @expression(model, sum(pg[g] for g in gen_ids))

        # Total active power demand
        Pd_s = sum((ref[:load][l]["pd"] for l in load_ids); init=0.0)

        # [LEFT PART]: Injected power at the supernode (s) = Pg - Pd
        P_s = Pg_s - Pd_s

        # [LEFT PART]: Include loss
        P_s += P_s*0.035  
        
        # All signed AC terminal flows
        ac_arcs_s = unique([a for b in buses for a in ref[:bus_arcs][b]])
        
        # Boundary-only AC terminal flows
        boundary_arcs_s = [a for a in ac_arcs_s if !(a[3] in buses)]
        P_boundary_s = @expression(model, sum(p[a] for a in boundary_arcs_s))

        # Shunt elements(using convexified V^2_s, w)
        Gsh_w_s = @expression(model, sum(ref[:shunt][s]["gs"] * w[ref[:shunt][s]["shunt_bus"]] for s in shunt_ids))

        # [RIGHT PART]: KCL without Pd_s, because it is moved to the left part
        total_power_flow_P = P_boundary_s + Gsh_w_s

        # [CONSTRAINT] inequality version of Tellegen’s theorem
        # -(P_d  + P_loss)  <= (-P_entering + P_leaving) + P_shunt
        @constraint(model, P_s <= total_power_flow_P)
        
    end

    return model
end
