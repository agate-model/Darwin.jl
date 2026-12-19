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

# ## Changing the sizes of Prochlorococcus
#
# `Darwin.construct()` selects `:FixedStoichiometry` by default.
# The Prochlorococcus group (`Pro`) starts with one size class.

using Agate.Introspection: pfts

model = Darwin.construct()
pfts(model).Pro

# Give Pro three logarithmically spaced equivalent spherical diameters
# from 0.5 to 0.8 µm. All other groups retain their default sizes.
# The outer `Pro` selects the component and the inner `Pro` names its
# plankton functional type.

pro_sizes = (n=3, min_esd=0.5, max_esd=0.8, spacing=:log)
custom = Darwin.construct(:FixedStoichiometry; plankton_pfts=(Pro=(Pro=pro_sizes,),))
pfts(custom).Pro

# To specify the diameters directly, use a vector such as
# `pro_sizes = [0.5, 0.6, 0.8]` or `pro_sizes = [0.7]` for one class.

# ```@docs
# Darwin.construct
# ```
