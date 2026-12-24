using Pkg; Pkg.activate("./demo")
using DEBtool_J
using GraphMakie
using GLMakie
# using CairoMakie

g = deb_graph()
graphplot(g; selector=false)

graphplot(std_animal(); selector=true)
graphplot(abj_animal(); selector=true)
