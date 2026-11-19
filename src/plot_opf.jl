using JuMP, PowerModels, Plots, NetworkLayout

# Generate drawing coordinates from the connections between active buses.
function automatic_positions(ref)
    bus_ids = sort(collect(keys(ref[:bus])))
    bus_index = Dict(id => k for (k, id) in enumerate(bus_ids))
    n = length(bus_ids)
    adjacency = zeros(Int, n, n)

    for branch in values(ref[:branch])
        i = bus_index[branch["f_bus"]]
        j = bus_index[branch["t_bus"]]
        adjacency[i, j] = 1
        adjacency[j, i] = 1
    end

    # The seed makes repeated drawings use the same layout.
    coordinates = NetworkLayout.spring(adjacency; seed=1)
    return Dict(id => Tuple(coordinates[k]) for (k, id) in enumerate(bus_ids))
end

"""
    plot_opf(data, model, positions=nothing; filename="opf_result.png")

Draw solved bus voltages, generator outputs, and both ends of each AC branch.
`data` must be the parsed per-unit data used to build your custom JuMP model.
Omit `positions` to generate a schematic layout from branch connections.
Alternatively, pass a dictionary mapping each bus ID to an (x, y) coordinate.
This simple version is intended for small cases without DC lines.
"""
function plot_opf(data, model, positions=nothing; filename="opf_result.png")
    is_solved_and_feasible(model) || error("Solve the model successfully before plotting.")
    get(data, "per_unit", false) || error("Expected parsed PowerModels data in per unit.")

    ref_all = PowerModels.build_ref(data)
    ref = ref_all[:it][PowerModels.pm_it_sym][:nw][PowerModels.nw_id_default]
    isempty(ref[:dcline]) || error("This simple plot supports cases without DC lines.")
    base_mva = data["baseMVA"]

    if positions === nothing
        positions = automatic_positions(ref)
    end

    # Set the drawing limits from the bus coordinates.
    bus_ids = sort(collect(keys(ref[:bus])))
    xs = [positions[i][1] for i in bus_ids]
    ys = [positions[i][2] for i in bus_ids]
    xmin, xmax = extrema(xs)
    ymin, ymax = extrema(ys)
    padding = 0.25 * max(xmax - xmin, ymax - ymin, 1.0)
    network = plot(title=get(data, "name", "AC OPF"), legend=false,
        framestyle=:none, grid=false, ticks=false, aspect_ratio=:equal,
        xlims=(xmin - padding, xmax + padding),
        ylims=(ymin - padding, ymax + padding))

    # Draw branches and label their solved P and Q at both ends.
    for (l, branch) in ref[:branch]
        i, j = branch["f_bus"], branch["t_bus"]
        xi, yi = positions[i]
        xj, yj = positions[j]
        plot!(network, [xi, xj], [yi, yj], color=:gray, linewidth=2)

        p_from = round(base_mva * value(model[:p][(l, i, j)]); digits=1)
        p_to   = round(base_mva * value(model[:p][(l, j, i)]); digits=1)
        q_from = round(base_mva * value(model[:q][(l, i, j)]); digits=1)
        q_to   = round(base_mva * value(model[:q][(l, j, i)]); digits=1)
        label = "L$l: $i → $j\nP: $p_from / $p_to MW\nQ: $q_from / $q_to MVAr"
        annotate!(network, (xi + xj)/2, (yi + yj)/2 + 0.12*padding,
            text(label, 8))
    end

    # Draw buses, voltage labels, and connected generator outputs.
    for i in bus_ids
        x, y = positions[i]
        generators = ref[:bus_gens][i]
        color = isempty(generators) ? :steelblue : :darkorange
        scatter!(network, [x], [y], markersize=14, color=color, markerstrokewidth=0)
        annotate!(network, x, y, text("$i", 10, :white))

        vm = round(value(model[:vm][i]); digits=3)
        va = round(rad2deg(value(model[:va][i])); digits=1)
        label = "V=$vm pu, θ=$(va)°"
        for g in generators
            pg = round(base_mva * value(model[:pg][g]); digits=1)
            qg = round(base_mva * value(model[:qg][g]); digits=1)
            label *= "\nG$g: $pg MW, $qg MVAr"
        end
        label_y = y >= 0 ? y + 0.30*padding : y - 0.30*padding
        annotate!(network, x, label_y, text(label, 9))
    end

    # Add an objective and legend panel on the right.
    panel = plot(xlims=(0, 1), ylims=(0, 1), legend=false,
        framestyle=:none, grid=false, ticks=false)
    objective = round(objective_value(model); digits=2)
    status = termination_status(model)
    summary = "OBJECTIVE\n$objective\n(model cost units)\n\nSTATUS\n$status\n\nBUS LABELS\nV: magnitude in pu\nθ: angle in degrees\nG: generator output\nOrange: generator bus\nBlue: other bus\n\nBRANCH LABELS\nFirst / second number:\nfrom-end / to-end\nPositive: bus into branch\nNegative: branch into bus\n\nLayout is schematic."
    annotate!(panel, 0.02, 0.95, text(summary, 11, :left, :top))

    figure = plot(network, panel,
        layout=Plots.grid(1, 2, widths=[0.78, 0.22]), size=(2000, 1300))
    mkpath(dirname(filename))
    savefig(figure, filename)
    return figure
end
