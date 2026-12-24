using DEBtool_J, GraphMakie, GLMakie

graphplot(deb_graph())                     # the std model, as above
graphplot(sbp_animal(); stage=Adult{NoGrowth,Feeding}())   # or stage=3
graphplot(deb_graph(organism); stage=2, node_size=35)   # into your own axis
