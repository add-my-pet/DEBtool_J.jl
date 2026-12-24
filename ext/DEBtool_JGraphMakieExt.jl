module DEBtool_JGraphMakieExt

# Draw DEB energy-flux diagrams from `deb_graph` with GraphMakie:
#
#     graphplot(deb_graph(std_animal()))
#     graphplot(std_animal(); stage=Juvenile())   # fluxes of one life stage
#     graphplot!(ax, deb_graph(organism); stage=2)
#     graphplot(abj_animal(); selector=true)       # switch stages with radio buttons

using DEBtool_J
using DEBtool_J: DEBGraph, AbstractLifeStage, lifecycle, lifestages, amp_code, _showname
using GraphMakie
using Makie
import Graphs
using MetaGraphsNext: label_for, labels

# Vertex positions laid out as the standard DEB diagram: food feeds the reserve,
# which is mobilised to the κ-split. The κ branch goes left to somatic maintenance
# and structure, the 1 - κ branch right to maturity maintenance, maturity and reproduction.
# TODO this is hardcoded and doesn't generalise
const STANDARD_LAYOUT = Dict{Symbol,Point2f}(
    :X => Point2f(0, 0),
    :E => Point2f(2, 0),
    :κ => Point2f(4, 0),
    :κ1 => Point2f(6, 1),
    :κ2 => Point2f(6, -1),
    :p_S => Point2f(8, 1),
    :V => Point2f(8, 2),
    :p_J => Point2f(8, -1),
    :E_H => Point2f(8, -2),
    :E_R => Point2f(8, -3),
)

# Colour and marker of each kind of vertex
_style(::EnvironmentNode) = (color=Makie.wong_colors()[3], marker=:circle)
_style(::StateNode) = (color=Makie.wong_colors()[1], marker=:rect)
_style(::SplitNode) = (color=Makie.wong_colors()[2], marker=:diamond)
_style(::SinkNode) = (color=RGBAf(0.5, 0.5, 0.5, 1), marker=:circle)
_style(::AbstractNodeKind) = (color=RGBAf(0.5, 0.5, 0.5, 1), marker=:circle)
const INACTIVE_COLOR = RGBAf(0.85, 0.85, 0.85, 1)
const INACTIVE_FILL = RGBAf(0.96, 0.96, 0.96, 1)
# Room around the outer vertices, which are drawn in pixels and not counted in the limits
const AXIS_MARGINS = (; xautolimitmargin=(0.1f0, 0.1f0), yautolimitmargin=(0.25f0, 0.25f0))

"""
    graphplot(g::DEBGraph; stage=nothing, selector=false, figure=(;), axis=(;), kw...)
    graphplot(organism::DEBAnimal; kw...)

Draw the energy-flux diagram `g` from [`deb_graph`](@ref) in a new figure,
laid out as the standard DEB diagram.

Fluxes active in no life stage are greyed out. With `stage`, a life stage of the
organism or its index in the life cycle, only the fluxes of that stage are coloured.
With `selector=true`, radio buttons beside the diagram switch between "All stages" and
each stage of the life cycle, starting at `stage`. Clicking them needs an interactive
backend such as GLMakie or WGLMakie.
`figure` and `axis` are passed to `Figure` and `Axis`, and other keywords to the
GraphMakie recipe, overriding the defaults here.

`graphplot!(ax, g; stage, kw...)` draws into an existing axis. Give that axis
`aspect=DataAspect()` and some `xautolimitmargin`/`yautolimitmargin` so the
outer vertices are not clipped.
"""
function GraphMakie.graphplot(g::DEBGraph; stage=nothing, selector=true, figure=(;), axis=(;), kw...)
    stage = _stage(g, stage)
    # Room for the radio buttons beside the diagram
    fig = selector ? Figure(; size=(1150, 600), figure...) : Figure(; figure...)
    ax = Axis(fig[1, 1]; title=_title(g, stage), aspect=DataAspect(), AXIS_MARGINS..., axis...)
    if selector
        # The stage shown, `nothing` for all, follows the radio buttons
        current = Observable{Union{Nothing,AbstractLifeStage}}(stage)
        _stage_selector!(fig[1, 2], g, current)
        colors = lift(s -> _flux_colors(g, s), current)
        nodes = lift(s -> _node_colors(g, s), current)
        on(s -> ax.title = _title(g, s), current; update=true)
        p = graphplot!(ax, g;
            edge_color=colors, elabels_color=colors,
            node_color=lift(n -> n.fill, nodes),
            node_attr=(; strokecolor=lift(n -> n.stroke, nodes)),
            nlabels_color=lift(n -> n.label, nodes),
            kw...)
    else
        p = graphplot!(ax, g; stage, kw...)
    end
    hidedecorations!(ax)
    hidespines!(ax)
    return Makie.FigureAxisPlot(fig, ax, p)
end

# Radio buttons in `pos` for "All stages" and each stage of `g`, setting `current`
function _stage_selector!(pos, g, current)
    options = Union{Nothing,AbstractLifeStage}[nothing; _stages(g)]
    grid = GridLayout(pos; tellheight=false, valign=:center)
    Label(grid[1, 1:2], "Life stage"; font=:bold, halign=:left)
    buttons = map(enumerate(options)) do (i, option)
        button = Checkbox(grid[i+1, 1];
            checked=option == current[],
            # Clicking a button selects it; it is unchecked only by selecting another
            onchange=_ -> (current[] = option; true),
            roundness=1, checkmark=:circle, checkmarksize=0.45, size=14,
        )
        Label(grid[i+1, 2], isnothing(option) ? "All stages" : _showname(option); halign=:left)
        return button
    end
    on(current) do selected
        for (button, option) in zip(buttons, options)
            button.checked[] = option == selected
        end
    end
    rowgap!(grid, 6)
    colgap!(grid, 8)
    return buttons
end
function GraphMakie.graphplot!(ax, g::DEBGraph; stage=nothing, kw...)
    attributes = _attributes(g, _stage(g, stage))
    # The GraphMakie recipe itself, with these defaults and the caller's keywords
    return invoke(GraphMakie.graphplot!, Tuple{Any,Any}, ax, g; attributes..., kw...)
end
GraphMakie.graphplot(o::DEBAnimal; kw...) = graphplot(deb_graph(o); kw...)
GraphMakie.graphplot!(ax, o::DEBAnimal; kw...) = graphplot!(ax, deb_graph(o); kw...)

# The life stages of the organism the graph was made from
_stages(g) = collect(AbstractLifeStage, values(lifestages(lifecycle(g[]))))

# The life stage to highlight: `nothing` for all stages, a stage, or its index
_stage(_, ::Nothing) = nothing
_stage(g, i::Integer) = _stages(g)[i]
function _stage(g, stage::AbstractLifeStage)
    stages = _stages(g)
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
    styles = [_style(n.kind) for n in nodes]
    node_colors = _node_colors(g, stage)
    fluxes = _fluxes(g)
    edge_colors = _flux_colors(g, stage)

    attributes = (;
        nlabels=[_subscripted(n.label) for n in nodes],
        nlabels_align=(:center, :center),
        nlabels_fontsize=18,
        nlabels_color=node_colors.label,
        node_color=node_colors.fill,
        node_strokewidth=2,
        node_attr=(; strokecolor=node_colors.stroke),
        node_marker=[s.marker for s in styles],
        node_size=45,
        elabels=[_subscripted(f.label) for f in fluxes],
        elabels_color=edge_colors,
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

# The fluxes of `g`, in the order of `Graphs.edges(g)`
_fluxes(g) = [g[label_for(g, Graphs.src(e)), label_for(g, Graphs.dst(e))] for e in Graphs.edges(g)]

# The vertex data of `g`, in the order of `Graphs.vertices(g)`
_nodes(g) = [g[label_for(g, v)] for v in Graphs.vertices(g)]

# Whether a vertex or flux is active in `stage`. With no stage, whether it is active
# in some stage.
_isactive(x, stage) = isnothing(stage) ? !isempty(x.stages) : any(==(stage), x.stages)

# Black for the fluxes active in `stage`, grey for the rest
_flux_colors(g, stage) = [_isactive(f, stage) ? RGBAf(0, 0, 0, 1) : INACTIVE_COLOR for f in _fluxes(g)]

# Fill, outline and label colours of the vertices: the colours of their kind when
# active in `stage`, grey when not
function _node_colors(g, stage)
    nodes = _nodes(g)
    active = [_isactive(n, stage) for n in nodes]
    styles = [_style(n.kind) for n in nodes]
    return (;
        fill=[a ? _lighten(s.color, 0.7) : INACTIVE_FILL for (a, s) in zip(active, styles)],
        stroke=[a ? s.color : INACTIVE_COLOR for (a, s) in zip(active, styles)],
        label=[a ? RGBAf(0, 0, 0, 1) : INACTIVE_COLOR for a in active],
    )
end

# An opaque colour `amount` of the way to white, so edges do not show through vertices
_lighten(c::RGBAf, amount) = RGBAf(c.r + amount * (1 - c.r), c.g + amount * (1 - c.g), c.b + amount * (1 - c.b), 1)

# "E_H" as E with subscript H
function _subscripted(label::AbstractString)
    parts = split(label, '_'; limit=2)
    return length(parts) == 1 ? rich(String(label)) : rich(String(parts[1]), subscript(String(parts[2])))
end

end
