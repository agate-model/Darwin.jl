# # Getting started
#
# Use Julia 1.11 or later. From the root of the Darwin.jl checkout, launch
# Julia with the package project active.
#
# ```sh
# julia --project=.
# ```
#
# Install the dependencies once at the Julia prompt.
#
# ```julia
# using Pkg
# Pkg.instantiate()
# ```
#
# Load Darwin.jl and check the version of the local package.

using Darwin

pkgversion(Darwin)
