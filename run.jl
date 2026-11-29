# Usage example: julia --project=. run.jl ./cases/case9.m
using JuMP, PowerModels, Ipopt, Gurobi
include(joinpath(@__DIR__, "src", "ac_opf_custom.jl"))
include(joinpath(@__DIR__, "src", "plot_opf.jl"))

# Get the path to the power system test case (.m)
length(ARGS) == 1 || error("Usage: julia --project=. run.jl path/to/case.m")
data = PowerModels.parse_file(abspath(ARGS[1]))

# Create an empty optimization model and select a solver
#= 
JuMP Model - a mathematical optimization problem represented in software. 
    It is composed of:
        Variables: quantities to determine, such as generator outputs and bus voltages
        Constraints: power balances, branch equations, and operating limits
        Objective: the generation cost to minimize

JuMP solver - a software package that incorporates algorithms for 
            finding solutions to one or more classes of problem;
            i.e., optimizing a set of mathematical models
=#
model = Model(Gurobi.Optimizer)
#model = Model(Ipopt.Optimizer)

# Add variables, objective, and constraints to the model
# k=0 would lead to a regular QC
build_qc_opf_enhanced(data, model, 3000)

# Solve the mathematical problem (JuMP function)
optimize!(model)

# Illustrate the result
if false
    figure = plot_opf(data, model; filename="results/opf.png")
    display(figure)
end

println("Termination status: ", termination_status(model))
if has_values(model)
    println("Objective value: ", objective_value(model))
end
