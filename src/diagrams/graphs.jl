# Energy-flux diagrams of DEB models as MetaGraphsNext graphs
#
# Vertices are the places energy sits or goes: food from the environment, the state
# variables, the κ-rule split, and the sinks where energy is dissipated.
# Edges are the energy fluxes (powers) between them, as in the standard DEB diagram
# (Kooijman 2010, fig. 2.4). Each flux records the life stages it is active in,
# found from the same functions the ODE uses, so the graph follows the life cycle.

"""
    AbstractNodeKind

What a [`DEBNode`](@ref) is: [`EnvironmentNode`](@ref), [`StateNode`](@ref),
[`SplitNode`](@ref) or [`SinkNode`](@ref).
"""
abstract type AbstractNodeKind end

"Energy entering from outside the organism, e.g. food."
struct EnvironmentNode <: AbstractNodeKind end
"A state variable of the ODE: reserve, structure, maturity or reproduction buffer."
struct StateNode <: AbstractNodeKind end
"A point where a flux divides, e.g. the κ-rule."
struct SplitNode <: AbstractNodeKind end
"Where energy leaves as dissipation, e.g. maintenance."
struct SinkNode <: AbstractNodeKind end

"""
    DEBNode

A vertex of a DEB diagram.

# Fields

- `kind`: an [`AbstractNodeKind`](@ref): `EnvironmentNode()`, `StateNode()`,
  `SplitNode()` or `SinkNode()`.
- `label`: the DEB label, e.g. `"E"` or `"κ"`.
- `description`: what the vertex is.
"""
struct DEBNode
    kind::AbstractNodeKind
    label::String
    description::String
    stages::Vector{AbstractLifeStage}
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
    allstages = collect(AbstractLifeStage, values(lifestages(lifecycle(organism))))
    active(f) = filter(f, allstages)

    assimilate_stages = active(_assimilates)
    growth_stages = active(_grows)
    maturity_stages = active(_matures)
    reproducing_stages = active(_reproduces)

    g = MetaGraph(Graphs.DiGraph();
        label_type=Symbol,
        vertex_data_type=DEBNode,
        edge_data_type=DEBFlux,
        graph_data=organism,
        weight_function=Returns(1.0),
        default_weight=1.0,
    )

    # TODO this is specific to the std model and not generalised
    g[:X] = DEBNode(EnvironmentNode(), "X", "food", assimilate_stages)
    g[:E] = DEBNode(StateNode(), "E", "reserve", allstages)
    g[:κ] = DEBNode(SplitNode(), "κ", "κ-rule split of the mobilised reserve", allstages)
    g[:κ1] = DEBNode(SplitNode(), "s", "somatic branch", allstages)
    g[:κ2] = DEBNode(SplitNode(), "j", "maturity branch", allstages)
    g[:V] = DEBNode(StateNode(), "V", "structure, V = L³", allstages)
    g[:E_H] = DEBNode(StateNode(), "E_H", "maturity", maturity_stages)
    g[:E_R] = DEBNode(StateNode(), "E_R", "reproduction buffer", reproducing_stages)
    g[:p_S] = DEBNode(SinkNode(), "p_S", "somatic maintenance, dissipated", allstages)
    g[:p_J] = DEBNode(SinkNode(), "p_J", "maturity maintenance, dissipated", allstages)

    g[:X, :E] = DEBFlux("p_A", "assimilation", "{p_Am} s_M f L²", assimilate_stages)
    g[:E, :κ] = DEBFlux("p_C", "mobilisation", "E (s_M v / L - r)", allstages)
    g[:κ, :κ1] = DEBFlux("S", "somatic branch", "κ p_C", allstages)
    g[:κ, :κ2] = DEBFlux("J", "maturity branch", "(1 - κ) p_C", allstages)

    g[:κ1, :p_S] = DEBFlux("p_S", "somatic maintenance", "[p_M] L³", allstages)
    g[:κ1, :V] = DEBFlux("p_G", "growth", "κ p_C - p_S", growth_stages)
    g[:κ2, :p_J] = DEBFlux("p_J", "maturity maintenance", "k_J E_H", allstages)
    g[:κ2, :E_H] = DEBFlux("p_R", "maturation", "(1 - κ) p_C - p_J", maturity_stages)
    g[:κ2, :E_R] = DEBFlux("p_R", "reproduction", "(1 - κ) p_C - p_J", reproducing_stages)
    return g
end

# Whether a stage takes in energy: it feeds, or the mother supplies it
_assimilates(stage::AbstractLifeStage) = !iszero(stage_food(stage, 1.0))
# Whether a stage builds structure
_grows(stage::AbstractLifeStage) = !iszero(growth_rate(morph(stage), 1.0))
# Whether a stage matures
_matures(stage::AbstractLifeStage) = !iszero(to_maturity(stage, 1.0))
# Whether a stage reproduces
_reproduces(stage::AbstractLifeStage) = !iszero(to_reproduction(stage, 1.0))

_kindname(::EnvironmentNode) = "Environment"
_kindname(::StateNode) = "State"
_kindname(::SplitNode) = "Split"
_kindname(::SinkNode) = "Sink"
_kindname(k::AbstractNodeKind) = string(nameof(typeof(k)))

function Base.show(io::IO, n::DEBNode)
    print(io, n.label, " (", _kindname(n.kind), "): ", n.description)
end
function Base.show(io::IO, f::DEBFlux)
    print(io, f.label, " = ", f.expression, ", ", f.description, ", in ")
    if isempty(f.stages)
        print(io, "no stage")
    else
        join(io, map(_showname, f.stages), ", ")
    end
end
