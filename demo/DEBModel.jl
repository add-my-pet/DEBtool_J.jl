# Purpose: graphs.jl and the GraphMakieExt can make an interactive graph from the std model
# but this model does not hold any topological information
# TODO extend the DEB animal interface to include topological information

using DEBtool_J
using DEBtool_J: AbstractLifeStage, AbstractTransition

############################################################################################

############################################################################################
# graphs structure for displaying and organising
# vertices hold either state variables, splits, outputs, or synthesizing units
# the stages for which they appear are included in the vertex definition
# which tells us when that vertex or edge will exist
abstract type VertexType end

struct BranchSplit <: VertexType end
struct SynthesizingUnit <: VertexType end
struct Empty <: VertexType end

# we want to represent all the standard DEB variables plus allow for new ones e.g. Damage
abstract type AbstractStateVariable <: VertexType end

struct Food{T} <: AbstractStateVariable
    val::T
end
struct Product{T} <: AbstractStateVariable
    val::T
end
struct Reserve{T} <: AbstractStateVariable
    val::T
end
struct Structure{T} <: AbstractStateVariable
    val::T
end
struct Maturity{T} <: AbstractStateVariable
    val::T
end
struct Reproduction{T} <: AbstractStateVariable
    val::T
end

struct Vertex{VT<:VertexType,S<:Tuple{Vararg{AbstractLifeStage}}}
    val::VT
    stages::S
end

struct Edge{S<:Tuple{Vararg{AbstractLifeStage}}}
    src::Vertex
    dst::Vertex
    stages::S
end
Edge(src::Vertex, dst::Vertex) = Edge(src, dst, Tuple(intersect(src.stages, dst.stages)))
Edge(src_dst::Pair{Vertex,Vertex}) = Edge(src_dst...)

############################################################################################
@kwdef struct DEBModel{
    V<:Vector{Vertex},
    E<:Vector{Edge},
    L<:AbstractLifeSequence,
    TR<:AbstractTemperatureResponse
}
    statevariables
    edges::E = _std_edges()
    lifecycle::L = _std_lifecycle()
    temperatureresponse::TR = ArrheniusResponse()
end

_std_vertices() = [
    Food(:X),
    Product(:P),
    Reserve(:E),
    Structure(:V),
    Maturity(:H),
    Reproduction(:R)
]

_std_edges() = [
    Vertex(Food(:X1)) => Vertex(Product(:P1)),
    Vertex(Food())
]

_std_lifecycle() = LifeCycle(
    Fertilization() => Embryo(),
    Birth() => Juvenile(),
    Puberty() => Adult(),
)

#TODO new strategy:
# a new graph for each life stage
# plus a list of vertices which each graph points to
