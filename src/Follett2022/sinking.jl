function sinking_speeds(grid, plankton_pfts, scalar_type)
    (isnothing(grid) || topology(grid, 3) === Flat) && return nothing

    family = Follett2022()
    layout = Agate.Components.realize_model_layout(
        component_definitions(family);
        plankton_pfts,
        plankton_defaults=default_plankton_pfts(family),
        scalar_type=something(scalar_type, eltype(grid)),
    )

    # run33_5 sets BIOSINK for the eight phototroph groups and zero for Zoo.
    # Bact retains the Darwin3 default. Both power laws use biovolume in µm³.
    speeds = Pair{Symbol,Float64}[]
    for group in (:Pro, :Syn, :PicoEuk, :Cocco, :Diazo, :Tricho, :Diatom, :Dino, :Bact)
        prefactor, exponent = if group === :Bact
            (0.028 / day, 0.39)
        else
            (6.951416635391563e-7 / second, 0.85 / 3)
        end
        states = component_state_tracers(layout, group)
        for (i, diameter) in pairs(component_diameters(layout, group))
            speed = allometric_scaling_power(prefactor, exponent, diameter)
            for tracers in values(states)
                push!(speeds, tracers[i] => speed)
            end
        end
    end

    detritus = 10 / day
    return (;
        speeds...,
        PIC=15 / day,
        POC=detritus,
        PON=detritus,
        POP=detritus,
        POFe=detritus,
        POSi=detritus,
    )
end
