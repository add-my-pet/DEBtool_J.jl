# Custom DEB model struct implementation to test out ideas
# and see what is needed for graphs
#
# See modes.jl

using DEBtool_J

@kwdef struct DEBModel
    foods::X
    reserves::E
    structures::V
    morph::M
    lifecycle::L
    temperatureresponse::TR
end
