module DEBtool_JGraphMakieExt

# Draw DEB energy-flux diagrams from `deb_graph` with GraphMakie:
#
#     graphplot(deb_graph(std_animal()))
#     graphplot(std_animal(); stage=Juvenile())   # fluxes of one life stage
#     graphplot!(ax, deb_graph(organism); stage=2)

using DEBtool_J
using DEBtool_J: DEBGraph, AbstractLifeStage, lifecycle, lifestages, amp_code, _showname
using GraphMakie
using Makie
import Graphs
using MetaGraphsNext: label_for, labels

# Vertex positions laid out as the standard DEB diagram: food feeds the reserve,
# which is mobilised to the κ-split. The κ branch goes left to somatic maintenance
# and structure, the 1 - κ branch right to maturity maintenance, maturity and reproduction.
const STANDARD_LAYOUT = Dict{Symbol,Point2f}(
    :X => Point2f(0, 2), :E => Point2f(2, 2), :κ => Point2f(2, 1),
    :p_S => Point2f(0.5, 0), :V => Point2f(1.5, 0),
    :p_J => Point2f(2.5, 0), :E_H => Point2f(3.5, 0), :E_R => Point2f(4.5, 0),
)

# Colour and marker of each kind of vertex
const KIND_STYLE = Dict{Symbol,@NamedTuple{color::RGBAf, marker::Symbol}}(
    :environment => (color=Makie.wong_colors()[3], marker=:circle),
    :state => (color=Makie.wong_colors()[1], marker=:rect),
    :split => (color=Makie.wong_colors()[2], marker=:diamond),
    :sink => (color=RGBAf(0.5, 0.5, 0.5, 1), marker=:circle),
)
const UNKNOWN_KIND_STYLE = (color=RGBAf(0.5, 0.5, 0.5, 1), marker=:circle)
const INACTIVE_COLOR = RGBAf(0.85, 0.85, 0.85, 1)
# Room around the outer vertices, which are drawn in pixels and not counted in the limits
const AXIS_MARGINS = (; xautolimitmargin=(0.1f0, 0.1f0), yautolimitmargin=(0.25f0, 0.25f0))

"""
    graphplot(g::DEBGraph; stage=nothing, figure=(;), axis=(;), kw...)
    graphplot(organism::DEBAnimal; kw...)

Draw the energy-flux diagram `g` from [`deb_graph`](@ref) in a new figure,
laid out as the standard DEB diagram.

Fluxes active in no life stage are greyed out. With `stage`, a life stage of the
organism or its index in the life cycle, only the fluxes of that stage are coloured.
`figure` and `axis` are passed to `Figure` and `Axis`, and other keywords to the
GraphMakie recipe, overriding the defaults here.

`graphplot!(ax, g; stage, kw...)` draws into an existing axis. Give that axis
`aspect=DataAspect()` and some `xautolimitmargin`/`yautolimitmargin` so the
outer vertices are not clipped.
"""
function GraphMakie.graphplot(g::DEBGraph; stage=nothing, figure=(;), axis=(;), kw...)
    stage = _stage(g, stage)
    fig = Figure(; figure...)
    ax = Axis(fig[1, 1]; title=_title(g, stage), aspect=DataAspect(), AXIS_MARGINS..., axis...)
    p = graphplot!(ax, g; stage, kw...)
    hidedecorations!(ax)
    hidespines!(ax)
    return Makie.FigureAxisPlot(fig, ax, p)
end
function GraphMakie.graphplot!(ax, g::DEBGraph; stage=nothing, kw...)
    attributes = _attributes(g, _stage(g, stage))
    # The GraphMakie recipe itself, with these defaults and the caller's keywords
    return invoke(GraphMakie.graphplot!, Tuple{Any,Any}, ax, g; attributes..., kw...)
end
GraphMakie.graphplot(o::DEBAnimal; kw...) = graphplot(deb_graph(o); kw...)
GraphMakie.graphplot!(ax, o::DEBAnimal; kw...) = graphplot!(ax, deb_graph(o); kw...)

# The life stage to highlight: `nothing` for all stages, a stage, or its index
_stage(_, ::Nothing) = nothing
_stage(g, i::Integer) = values(lifestages(lifecycle(g[])))[i]
function _stage(g, stage::AbstractLifeStage)
    stages = values(lifestages(lifecycle(g[])))
    any(==(stage), stages) ||
        throw(ArgumentError("$(_showname(stage)) is not a stage of the life cycle: $(join(map(_showname, stages), ", "))"))
    return stage
end

function _title(g, stage)
    code = amp_code(g[])
    title = isnothing(code) ? "DEB energy fluxes" : "DEB energy fluxes, $code model"
    return isnothing(stage) ? title : string(title, ", ", _showname(stage))
end

function _attributes(g, stage)
    vertex_labels = [label_for(g, v) for v in Graphs.vertices(g)]
    nodes = [g[l] for l in vertex_labels]
    styles = [get(KIND_STYLE, n.kind, UNKNOWN_KIND_STYLE) for n in nodes]
    edge_labels = [(label_for(g, Graphs.src(e)), label_for(g, Graphs.dst(e))) for e in Graphs.edges(g)]
    fluxes = [g[a, b] for (a, b) in edge_labels]
    active = [isnothing(stage) ? !isempty(f.stages) : any(==(stage), f.stages) for f in fluxes]
    edge_colors = [a ? RGBAf(0, 0, 0, 1) : INACTIVE_COLOR for a in active]

    attributes = (;
        nlabels=[_subscripted(n.label) for n in nodes],
        nlabels_align=(:center, :center),
        nlabels_fontsize=18,
        node_color=[_lighten(s.color, 0.7) for s in styles],
        node_strokewidth=2,
        node_attr=(; strokecolor=[s.color for s in styles]),
        node_marker=[s.marker for s in styles],
        node_size=45,
        elabels=[_subscripted(f.label) for f in fluxes],
        elabels_color=[a ? RGBAf(0, 0, 0, 1) : INACTIVE_COLOR for a in active],
        elabels_fontsize=16,
        elabels_rotation=0,
        elabels_distance=12,
        edge_color=edge_colors,
        edge_width=2,
        arrow_shift=:end,
        arrow_size=15,
    )
    # The standard layout, unless the graph has vertices it does not place
    if all(in(keys(STANDARD_LAYOUT)), vertex_labels)
        attributes = (; attributes..., layout=[STANDARD_LAYOUT[l] for l in vertex_labels])
    end
    return attributes
end

# An opaque colour `amount` of the way to white, so edges do not show through vertices
_lighten(c::RGBAf, amount) = RGBAf(c.r + amount * (1 - c.r), c.g + amount * (1 - c.g), c.b + amount * (1 - c.b), 1)

# "E_H" as E with subscript H
function _subscripted(label::AbstractString)
    parts = split(label, '_'; limit=2)
    return length(parts) == 1 ? rich(String(label)) : rich(String(parts[1]), subscript(String(parts[2])))
end

end
