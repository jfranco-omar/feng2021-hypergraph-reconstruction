import Pkg
Pkg.activate(@__DIR__)
Pkg.add(["JuMP", "HiGHS", "CSV", "DataFrames", "CodecZlib", "XLSX", "Graphs", "StatsBase"])
Pkg.precompile()
println("JULIA SETUP DONE")
