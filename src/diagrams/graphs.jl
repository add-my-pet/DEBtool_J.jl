# Energy-flux diagrams of DEB models as MetaGraphsNext graphs
#
# Vertices are the places energy sits or goes: food from the environment, the state
# variables, the κ-rule split, and the sinks where energy is dissipated.
# Edges are the energy fluxes (powers) between them, as in the standard DEB diagram
# (Kooijman 2010, fig. 2.4). Each flux records the life stages it is active in,
# found from the same functions the ODE uses, so the graph follows the life cycle.

"""
    DEBNode

A vertex of a DEB diagram.

# Fields

- `kind`: `:environment`, `:state`, `:split` or `:sink`.
- `label`: the DEB label, e.g. `"E"` or `"κ"`.
- `description`: what the vertex is.
"""
struct DEBNode
    kind::Symbol
    label::String
    description::String
end

"""
    DEBFlux

An edge of a DEB diagram: an energy flux (power) from one vertex to another.

# Fields

- `label`: the DEB label of the flux, e.g. `"p_A"`.
- `description`: what the flux is.
- `expression`: the flux in terms of states and parameters, as in the unscaled ODE.
- `stages`: the life stages in which the flux is active.
"""
struct DEBFlux
    label::String
    description::String
    expression::String
    stages::Vector{AbstractLifeStage}
end

"""
    DEBGraph

A DEB diagram from [`deb_graph`](@ref): a `MetaGraph` with `Symbol` labels,
[`DEBNode`](@ref) vertex data and [`DEBFlux`](@ref) edge data.

Load GraphMakie and a Makie backend to draw one with `graphplot`.
"""
const DEBGraph = MetaGraph{<:Integer,<:Graphs.AbstractGraph,Symbol,DEBNode,DEBFlux}

"""
    deb_graph(organism::DEBAnimal = std_animal())

The energy-flux diagram of `organism` as a `MetaGraph` from MetaGraphsNext.jl,
with `Symbol` vertex labels, [`DEBNode`](@ref) vertex data, [`DEBFlux`](@ref)
edge data and `organism` as the graph data.

Vertices:

- `:X` food, `:E` reserve, `:κ` the κ-rule split,
- `:V` structure, `:E_H` maturity, `:E_R` reproduction buffer,
- `:p_S` somatic maintenance and `:p_J` maturity maintenance, which dissipate.

Each flux lists the stages of `organism` it is active in: assimilation in stages that
feed, growth in stages that grow, and `p_R` goes to maturity in maturing stages and
to the reproduction buffer in reproducing stages.

# Example

```julia
g = deb_graph(std_animal())
g[:X, :E]                        # the assimilation flux p_A
g[:κ, :E_R].stages               # (Adult(Isomorph, Feeding),)
collect(MetaGraphsNext.labels(g))
```
"""
function deb_graph(organism::DEBAnimal=std_animal())
    stages = collect(AbstractLifeStage, values(lifestages(lifecycle(organism))))
    active(f) = filter(f, stages)

    g = MetaGraph(Graphs.DiGraph();
        label_type=Symbol,
        vertex_data_type=DEBNode,
        edge_data_type=DEBFlux,
        graph_data=organism,
        weight_function=Returns(1.0),
        default_weight=1.0,
    )

    g[:X] = DEBNode(:environment, "X", "food")
    g[:E] = DEBNode(:state, "E", "reserve")
    g[:κ] = DEBNode(:split, "κ", "κ-rule split of the mobilised reserve")
    g[:V] = DEBNode(:state, "V", "structure, V = L³")
    g[:E_H] = DEBNode(:state, "E_H", "maturity")
    g[:E_R] = DEBNode(:state, "E_R", "reproduction buffer")
    g[:p_S] = DEBNode(:sink, "p_S", "somatic maintenance, dissipated")
    g[:p_J] = DEBNode(:sink, "p_J", "maturity maintenance, dissipated")

    g[:X, :E] = DEBFlux("p_A", "assimilation", "{p_Am} s_M f L²",
        active(_assimilates))
    g[:E, :κ] = DEBFlux("p_C", "mobilisation", "E (s_M v / L - r)",
        stages)
    g[:κ, :p_S] = DEBFlux("p_S", "somatic maintenance", "[p_M] L³",
        stages)
    g[:κ, :V] = DEBFlux("p_G", "growth", "κ p_C - p_S",
        active(_grows))
    g[:κ, :p_J] = DEBFlux("p_J", "maturity maintenance", "k_J E_H",
        stages)
    g[:κ, :E_H] = DEBFlux("p_R", "maturation", "(1 - κ) p_C - p_J",
        active(s -> !iszero(to_maturity(s, 1.0))))
    g[:κ, :E_R] = DEBFlux("p_R", "reproduction", "(1 - κ) p_C - p_J",
        active(s -> !iszero(to_reproduction(s, 1.0))))
    return g
end

# Whether a stage takes in energy: it feeds, or the mother supplies it
_assimilates(stage::AbstractLifeStage) = !iszero(stage_food(stage, 1.0))
# Whether a stage builds structure
_grows(stage::AbstractLifeStage) = !iszero(growth_rate(morph(stage), 1.0))

function Base.show(io::IO, n::DEBNode)
    print(io, n.label, " (", n.kind, "): ", n.description)
end
function Base.show(io::IO, f::DEBFlux)
    print(io, f.label, " = ", f.expression, ", ", f.description, ", in ")
    if isempty(f.stages)
        print(io, "no stage")
    else
        join(io, map(_showname, f.stages), ", ")
    end
end
