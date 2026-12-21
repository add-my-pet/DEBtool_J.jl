module DEBtool_JMakieExt

using DEBtool_J
using Makie
using ModelParameters
using DataInterpolations
using Unitful: Unitful, Quantity, ustrip, unit, @u_str
using DEBtool_J: DEBSolution, Maturing, allocation

# Plots of simulation outputs ------------------------------------------------------
#
# Each `_draw_*!` function adds plots to an axis once, from `data`: an Observable of
# `(; result, output_series, times)`. Static plots use a constant Observable; the
# interactive plot updates it, and every plot follows.

# A regular grid over the simulated time span, in days
function _default_times(result::DEBSolution; length=1000)
    simulated_times = ustrip.(u"d", times(result))
    return range(first(simulated_times), last(simulated_times); length)
end

_data(result::DEBSolution, times) = Observable((; result, output_series=_outputs(result, times), times))

_end_time(result) = ustrip(u"d", last(DEBtool_J.times(result)))

# Outputs at each of `times` (days). Past the end of the simulation, e.g. after
# death, every value is NaN, so the series keep their length.
function _outputs(result, times)
    t_end = _end_time(result)
    after_end = map(x -> x isa Number ? x * NaN : x, outputs(result, t_end))
    return map(t -> t <= t_end ? outputs(result, t) : merge(after_end, (; t=t * u"d")), times)
end

_finite_maximum(x) = maximum(filter(isfinite, x); init=0.0)

# Values of output `name` in a fixed unit: days for time, otherwise the unit of the first value
_unit(name::Symbol, output_series) = name == :t ? u"d" : unit(getproperty(first(output_series), name))
_values(name::Symbol, output_series) =
    ustrip.(_unit(name, output_series), getproperty.(output_series, name))
_axis_label(name::Symbol, output_series) =
    name == :t ? "time (d)" : string(name, " (", _unit(name, output_series), ")")

# x position of the transition ending each stage, the last at death, against output
# `against`: NaN if not reached
function _transition_positions(result, against)
    reached = transition_times(result)
    return map(collect(result.ends)) do transition
        i = findfirst(pair -> first(pair) == transition, reached)
        isnothing(i) && return NaN
        output = outputs(result, last(reached[i]))
        ustrip(_unit(against, (output,)), getproperty(output, against))
    end
end
_transition_names(result) = [string(nameof(typeof(transition))) for transition in result.ends]

# Dashed lines at each transition, labelled at `label_height` (an Observable)
function _draw_transitions!(axis, data, against; label_height=nothing)
    positions = lift(d -> _transition_positions(d.result, against), data)
    lines = vlines!(axis, positions; color=:black, linestyle=:dash, linewidth=1)
    isnothing(label_height) && return (; lines)
    label_positions = lift((xs, y) -> Point2f.(xs, y), positions, label_height)
    labels = text!(axis, label_positions; text=_transition_names(data[].result),
        rotation=π / 2, align=(:right, :bottom), fontsize=12)
    return (; lines, labels)
end

# Bands stacked from zero. `layer_values` is an Observable of one vector per layer.
function _draw_stacked_bands!(axis, x, layer_values, labels, colors)
    uppers = lift(layers -> accumulate((lower, layer) -> lower .+ layer, layers), layer_values)
    bands = map(eachindex(labels)) do i
        lower = lift(u -> i == 1 ? zero(u[1]) : u[i-1], uppers)
        upper = lift(u -> u[i], uppers)
        band!(axis, x, lower, upper; color=colors[i], label=labels[i])
    end
    total = lift(last, uppers)
    return bands, total
end

const POWER_COLORS = (
    p_S=:deepskyblue, p_G=:gold, p_J=:seagreen3, maturation=:palegreen, reproduction=:tomato,
)
const OUTPUT_COLORS = (:darkgreen, :darkorange, :purple, :steelblue)

# Powers stacked by p_R destination: maturation before puberty, the buffer after
function _power_layers(d)
    power(name) = ustrip.(u"J/d", getproperty.(d.output_series, name))
    t_end = _end_time(d.result)
    is_maturing = [allocation(stage_at(d.result, min(t, t_end))) isa Maturing for t in d.times]
    p_R = power(:p_R)
    return [power(:p_S), power(:p_G), power(:p_J),
        ifelse.(is_maturing, p_R, 0.0), ifelse.(is_maturing, 0.0, p_R)]
end
const POWER_LABELS = ["somatic maintenance p_S", "growth p_G", "maturity maintenance p_J",
    "maturation p_R", "reproduction p_R"]

function _draw_powers!(axis, data; against=:t)
    x = lift(d -> _values(against, d.output_series), data)
    colors = [POWER_COLORS.p_S, POWER_COLORS.p_G, POWER_COLORS.p_J,
        POWER_COLORS.maturation, POWER_COLORS.reproduction]
    bands, total = _draw_stacked_bands!(axis, x, lift(_power_layers, data), POWER_LABELS, colors)
    p_A = lift(d -> ustrip.(u"J/d", getproperty.(d.output_series, :p_A)), data)
    assimilation = lines!(axis, x, p_A; color=:black, linewidth=2, label="assimilation p_A")
    label_height = lift((a, t) -> max(_finite_maximum(a), _finite_maximum(t)), p_A, total)
    transitions = _draw_transitions!(axis, data, against; label_height)
    return (; bands, assimilation, transitions)
end
_powers_axis(position, xlabel) =
    Axis(position; xlabel, ylabel="power (J/d)", title="Partition of mobilized reserve p_C")

# Layers of wet weight, those present in the outputs
const WEIGHT_LAYERS = (
    W_V=("structure W_V", :darkgreen), W_E=("reserve W_E", :grey70),
    W_R=("reproduction buffer W_R", :pink), offspring_W_w=("retained offspring", :orchid),
    W_s=("stomach contents W_s", :sienna),
)
_weight_names(output) = filter(name -> hasproperty(output, name), keys(WEIGHT_LAYERS))

function _draw_weights!(axis, data)
    x = lift(d -> _values(:t, d.output_series), data)
    names = _weight_names(first(data[].output_series))
    layers = lift(d -> [ustrip.(u"g", getproperty.(d.output_series, name)) for name in names], data)
    labels = [first(WEIGHT_LAYERS[name]) for name in names]
    colors = [last(WEIGHT_LAYERS[name]) for name in names]
    bands, total = _draw_stacked_bands!(axis, x, layers, labels, colors)
    transitions = _draw_transitions!(axis, data, :t; label_height=lift(_finite_maximum, total))
    return (; bands, transitions)
end
_weights_axis(position) =
    Axis(position; xlabel="time (d)", ylabel="wet weight (g)", title="Partition of wet weight W_w")

# Output names as titles, e.g. :O2_consumption => "O₂ consumption"
const OUTPUT_TITLES = Dict(
    :L => "structural length L", :L_w => "physical length L_w",
    :q => "ageing acceleration q", :h_A => "hazard rate h_A", :S => "survival S",
    :E_R => "reproduction buffer E_R",
    :p_D => "dissipation p_D", :reproduction_overhead => "reproduction overhead (1 - κ_R) p_R",
    :N => "offspring released N", :n_e => "offspring retained n_e", :E_B => "batch E_B",
    :E_s => "stomach energy E_s", :gut_fullness => "gut fullness",
    :W_s => "stomach contents W_s", :body_water => "body water",
    :water_gain => "water gain: food and metabolic, less faeces and N-waste",
    :p_X => "ingestion p_X", :p_W => "buffer draw p_W", :unpaid_maintenance => "maintenance paid by structure",
)
_title(name::Symbol) = startswith(string(name), "offspring_") ?
    "retained offspring " * _title(Symbol(chopprefix(string(name), "offspring_"))) :
    get(OUTPUT_TITLES, name, replace(string(name), "CO2" => "CO₂", "O2" => "O₂", "_" => " "))
_title(names::Tuple) = join(map(_title, names), " and ")

# A panel shows one output, or a tuple of outputs with the same units
_names(name::Symbol) = (name,)
_names(names::Tuple) = names

function _check_panel(panel, output_series)
    units = map(name -> _unit(name, output_series), _names(panel))
    allequal(units) || throw(ArgumentError("outputs $(_names(panel)) share a panel but have units $units"))
end

function _draw_output!(axis, data, panel)
    _check_panel(panel, data[].output_series)
    x = lift(d -> _values(:t, d.output_series), data)
    lines = map(enumerate(_names(panel))) do (i, name)
        y = lift(d -> _values(name, d.output_series), data)
        color = OUTPUT_COLORS[mod1(i, length(OUTPUT_COLORS))]
        lines!(axis, x, y; color, linewidth=2, label=_title(name))
    end
    transitions = _draw_transitions!(axis, data, :t)
    return (; lines, transitions)
end
_output_axis(position, panel, output_series) = Axis(position; xlabel="time (d)",
    ylabel=string(_unit(first(_names(panel)), output_series)), title=_title(panel))
_output_legend!(axis, panel) =
    length(_names(panel)) > 1 && axislegend(axis; position=:lt, framevisible=false, labelsize=11)

_legend!(position, axis) = Legend(position, axis; framevisible=false, labelsize=12)

# Public plotting functions ---------------------------------------------------------

DEBtool_J.plot_powers!(axis::Axis, result::DEBSolution; times=_default_times(result), against=:t) =
    _draw_powers!(axis, _data(result, times); against)
DEBtool_J.plot_weights!(axis::Axis, result::DEBSolution; times=_default_times(result)) =
    _draw_weights!(axis, _data(result, times))
DEBtool_J.plot_output!(axis::Axis, result::DEBSolution, panel; times=_default_times(result)) =
    _draw_output!(axis, _data(result, times), panel)

function DEBtool_J.plot_powers(result::DEBSolution;
    times=_default_times(result), against=:t, size=(900, 500),
)
    figure = Figure(; size)
    data = _data(result, times)
    axis = _powers_axis(figure[1, 1], _axis_label(against, data[].output_series))
    _draw_powers!(axis, data; against)
    _legend!(figure[1, 2], axis)
    return figure
end

function DEBtool_J.plot_weights(result::DEBSolution; times=_default_times(result), size=(900, 500))
    figure = Figure(; size)
    axis = _weights_axis(figure[1, 1])
    _draw_weights!(axis, _data(result, times))
    _legend!(figure[1, 2], axis)
    return figure
end

const DEFAULT_OUTPUT_VARIABLES = (
    :L_w, :O2_consumption, :CO2_production, :metabolic_water,
    :N_waste_production, :food_intake, :faeces_production, (:heat, :free_energy_dissipation),
)

function _check_variables(variables, columns)
    isempty(variables) && throw(ArgumentError("`variables` must not be empty"))
    columns > 0 || throw(ArgumentError("`columns` must be positive"))
end

# Weights and powers side by side, each with its legend
function _top_row!(position, data)
    top = GridLayout(position)
    weights_axis = _weights_axis(top[1, 1])
    _draw_weights!(weights_axis, data)
    _legend!(top[1, 2], weights_axis)
    powers_axis = _powers_axis(top[1, 3], "time (d)")
    _draw_powers!(powers_axis, data)
    _legend!(top[1, 4], powers_axis)
    return [weights_axis, powers_axis]
end

# One axis per panel in `variables`, in `columns` columns from row `first_row`
function _output_panels!(layout, data, variables, columns; first_row)
    return map(enumerate(variables)) do (i, panel)
        row, column = divrem(i - 1, columns)
        axis = _output_axis(layout[first_row + row, 1 + column], panel, data[].output_series)
        _draw_output!(axis, data, panel)
        _output_legend!(axis, panel)
        axis
    end
end

function DEBtool_J.plot_outputs(result::DEBSolution;
    times=_default_times(result), variables=DEFAULT_OUTPUT_VARIABLES, columns=min(4, length(variables)),
    size=(1250, 250 * (1 + cld(length(variables), max(columns, 1)))),
)
    _check_variables(variables, columns)
    figure = Figure(; size)
    data = _data(result, times)
    _top_row!(figure[1, 1:columns], data)
    _output_panels!(figure.layout, data, variables, columns; first_row=2)
    rowsize!(figure.layout, 1, Relative(1.5 / (1.5 + cld(length(variables), columns))))
    return figure
end

# Interactive plot, with a slider for each `Param` -------------------------------

function _format_value(x::Number)
    text = string(round(x; sigdigits=3))
    return endswith(text, ".0") ? chop(text; tail=2) : text
end
_format_value(x::Quantity) = string(_format_value(ustrip(x)), " ", unit(x))

# Slider range: across `bounds` if the Param has them, 0 to 1 for a unitless
# fraction, 0 to one unit for zero, otherwise 0 to twice the value.
# The value itself is always on the range.
function _slider_range(value, bounds; steps=100)
    low, high = if bounds isa Tuple
        bounds
    elseif iszero(value)
        (zero(value), oneunit(value))
    elseif value isa Real && 0 < value < 1
        (zero(value), one(value))
    else
        (zero(value), 2value)
    end
    return sort!(unique!([collect(range(low, high; length=steps + 1)); value]))
end

# A grid of sliders for the `Param`s in `par`, in `ncolumns` columns at `position`.
# Returns an Observable of the parameters without Param wrappers, updated by the sliders.
function _parameter_sliders!(position, par; ncolumns)
    model = Model(par)
    names = string.(model[:fieldname])
    values = collect(ModelParameters.paramswithunits(model))
    bounds = haskey(model, :bounds) ? collect(ModelParameters.paramswithunits(model, :bounds)) :
        fill(nothing, length(values))
    parameters = Observable(stripparams(par))
    per_column = cld(length(values), ncolumns)
    for (column, indices) in enumerate(Iterators.partition(eachindex(values), per_column))
        specs = [(; label=names[i], range=_slider_range(values[i], bounds[i]),
            startvalue=values[i], format=_format_value) for i in indices]
        grid = SliderGrid(position[1, column], specs...)
        for (i, slider) in zip(indices, grid.sliders)
            on(slider.value) do value
                values[i] = value
                model[:val] = ModelParameters.stripunits(model, Tuple(values))
                parameters[] = stripparams(model)
            end
        end
    end
    return parameters
end

# Sliders for the environment, at `position`: temperature (°C) and food f for a
# `ConstantEnvironment`, and the Arrhenius temperature T_A unless it is a `Param`
# (then it has a parameter slider already). Returns an Observable of a NamedTuple.
function _environment_sliders!(position, mbe)
    environment = mbe.environment
    names, specs = Symbol[], NamedTuple[]
    if environment isa ConstantEnvironment
        temperature = ustrip(u"°C", environment.temperature)
        push!(names, :temperature)
        push!(specs, (; label="T (°C)", range=_slider_range(temperature, (0.0, 45.0)),
            startvalue=temperature, format=_format_value))
        push!(names, :food)
        push!(specs, (; label="f", range=_slider_range(environment.food, (0.0, 1.0)),
            startvalue=environment.food, format=_format_value))
    end
    if haskey(mbe.par, :T_A) && !(mbe.par.T_A isa Param)
        T_A = stripparams(mbe.par).T_A
        push!(names, :T_A)
        push!(specs, (; label="T_A", range=_slider_range(T_A, (1000, 20000) .* oneunit(T_A)),
            startvalue=T_A, format=_format_value))
    end
    isempty(specs) && return Observable((;))
    grid = SliderGrid(position, specs...)
    return lift((values...) -> NamedTuple{Tuple(names)}(values), map(s -> s.value, grid.sliders)...)
end

# The mbe with the slider settings applied: T_A in the parameters, and the
# environment rebuilt with the new temperature, food and temperature response
function _apply_settings(mbe, par, settings)
    haskey(settings, :T_A) && (par = merge(par, (; T_A=settings.T_A)))
    environment = isempty(settings) ? mbe.environment :
        _rebuild_environment(mbe.environment, mbe.metabolism, par, settings)
    return DEBtool_J.rebuild(mbe; par, environment)
end
_temperature_response(metabolism, par) =
    DEBtool_J.basetypeof(metabolism.temperatureresponse)(par)
function _rebuild_environment(environment::ConstantEnvironment, metabolism, par, settings)
    temperature = haskey(settings, :temperature) ? u"K"(settings.temperature * u"°C") : environment.temperature
    food = get(settings, :food, environment.food)
    return ConstantEnvironment(; temperature, food, environment.breeding,
        temperatureresponse=_temperature_response(metabolism, par))
end
function _rebuild_environment(environment::Environment, metabolism, par, settings)
    (; time, temperature, food, breeding, interpolators) = environment
    interpolation = DEBtool_J.basetypeof(interpolators.temperature)
    return Environment(; time, temperature, food, breeding, interpolation,
        temperatureresponse=_temperature_response(metabolism, par))
end

"""
    plot(mbe::MetabolismBehaviorEnvironment; tspan, variables, npoints=300, ncolumns=3)

Interactive plot with a slider for each `Param` in `mbe.par`, and for the
environment: temperature and food f (for a `ConstantEnvironment`), and the
Arrhenius temperature T_A. Moving a slider re-runs the simulation and updates
the partitions of wet weight and of the powers, and a panel for each of
`variables` (see [`plot_outputs`](@ref)). Needs an interactive backend such as GLMakie.
"""
function Makie.plot(mbe::DEBtool_J.MetabolismBehaviorEnvironment;
    tspan,
    simulator=Simulator(; tspan),
    variables=(:L_w, :O2_consumption, (:heat, :free_energy_dissipation)),
    npoints=300,
    size=(1250, 950),
    ncolumns=3,
)
    _check_variables(variables, ncolumns)
    plotted_times = range(first(tspan), last(tspan); length=npoints)
    figure = Figure(; size)
    layout = GridLayout(figure[1, 1])
    sliders = GridLayout(figure[2, 1])
    parameters = _parameter_sliders!(sliders, mbe.par; ncolumns)
    settings = _environment_sliders!(sliders[1, ncolumns+1], mbe)
    run_model((par, settings)) = begin
        result = simulate(simulator, _apply_settings(mbe, par, settings))
        (; result, output_series=_outputs(result, plotted_times), times=plotted_times)
    end
    inputs = lift(tuple, parameters, settings)
    data = Observable(run_model(inputs[]))
    status = Observable("")
    Label(figure[3, 1], status; color=:firebrick, tellwidth=false)
    # `inputs` is an Observable updated by the sliders. `async_latest` skips
    # values superseded while a simulation runs. It updates from a background task,
    # which an uncaught error would stop, so failures keep the last plot and are reported.
    on(Makie.async_latest(inputs)) do input
        try
            data[] = run_model(input)
            status[] = ""
        catch exception
            message = first(sprint(showerror, exception), 300)
            @warn "Simulation failed for these parameters" exception
            status[] = "Simulation failed for these parameters: $message"
        end
    end
    columns = length(variables)
    axes = [_top_row!(layout[1, 1:columns], data);
        _output_panels!(layout, data, variables, columns; first_row=2)]
    # Plots update themselves; rescale the axes to the new data
    on(_ -> foreach(reset_limits!, axes), data)
    if mbe.environment isa Environment
        interpolators = mbe.environment.interpolators
        environment = GridLayout(layout[3, 1:columns])
        temperature_axis = Axis(environment[1, 1]; xlabel="time (d)", ylabel="°C", title="temperature")
        food_axis = Axis(environment[1, 2]; xlabel="time (d)", title="food")
        lines!(temperature_axis, interpolators.temperature.t, ustrip.(u"°C", interpolators.temperature.u); color=:red)
        lines!(food_axis, interpolators.food.t, interpolators.food.u; color=:green)
    end
    return figure
end

end
