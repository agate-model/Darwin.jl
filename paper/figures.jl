using NCDatasets
using Plots

# DarOne supplies X and Y indices, without longitude or latitude coordinates.
function box_grid(cells, values)
    grid = fill(NaN, 360, 160)
    grid[cells] = values
    return permutedims(grid)
end

function difference_panel(reference, model, label; options...)
    # White cells have no sample or a zero reference. Grey marks agreement.
    difference = @. ifelse(reference == 0, NaN, 100 * (model - reference) / reference)
    limit = maximum(abs, filter(isfinite, difference); init=0.0)
    # Keep very small percentages legible on the colour bar.
    power = 0 < limit < 0.1 ? -floor(Int, log10(limit)) : 0
    scale = 10.0^(-power)
    exponent = join(collect("⁰¹²³⁴⁵⁶⁷⁸⁹")[reverse(digits(power)) .+ 1])
    unit = power == 0 ? "%" : "× 10⁻$exponent %"
    if iszero(limit)
        unit = any(isfinite, difference) ? "0% throughout" : "no defined percentages"
    end
    bound = limit == 0 ? 1.0 : round(limit / scale, RoundUp; sigdigits=1)
    return heatmap(
        difference ./ scale;
        title="$label ($unit)",
        clims=(-bound, bound),
        colorbar=!iszero(limit),
        color=cgrad(["#994106", "#f0a654", "#e0e5e9", "#63b0d8", "#0c4477"]),
        options...,
    )
end

function figures(file; supplement=false)
    stem = splitext(file)[1]
    NCDataset(file) do ds
        cells = ds["cell"][:]
        window = ds.attrib["window"]
        names = ds["tracer"][:]
        native = ds["darone"][:, :]
        model = ds["darwin"][:, :]
        field(values, rows) = box_grid(cells, vec(sum(view(values, rows, :); dims=1)))
        maps = (; framestyle=:none, aspect_ratio=:equal, margin=3Plots.mm, titlefontsize=11)
        heading = "$window   |   $(length(cells)) independent boxes"
        note = "White marks unsampled cells or undefined percentages where DarOne is zero."

        # Sum the 31 pigment stocks within each model before comparing the totals.
        a, b = field(native, 71:101), field(model, 71:101)
        limits = (0, max(maximum(filter(isfinite, a)), maximum(filter(isfinite, b)), eps()))
        chlorophyll(grid, label) = heatmap(
            grid; title="$label (mg Chl m⁻³)", clims=limits, color=:viridis, maps...
        )
        main = plot(
            chlorophyll(a, "DarOne"),
            chlorophyll(b, "Darwin.jl"),
            difference_panel(a, b, "Darwin.jl minus DarOne, relative to DarOne"; maps...);
            layout=@layout([a b; c{0.65h}]),
            size=(940, 820),
            plot_title="Total chlorophyll   |   $heading\n$note",
            plot_titlefontsize=13,
            plot_titlevspan=0.11,
        )
        savefig(main, "$stem-chlorophyll.pdf")

        # Both integrations use the generated matrix. Compare it to the original table separately.
        generated = ds["palatability"][:, :]
        original = ds["original_palatability"][:, :]
        consumers = [24, 28, 32, 36, 40, 44, 47]
        axes = (;
            grid=false,
            xlabel="Prey class",
            ylabel="Consumer class",
            yflip=true,
            yticks=(consumers .- 23, string.(consumers)),
            titlefontsize=11,
        )
        matrix = plot(
            heatmap(
                replace(100 .* generated, 0 => NaN);
                title="Shared palatability (%)",
                clims=(0, 100),
                color=:viridis,
                axes...,
            ),
            difference_panel(
                original, generated, "Relative to the original DarOne table"; axes...
            );
            size=(1060, 350),
            margin=4Plots.mm,
            plot_title="Palatability   |   Darwin.jl compared with the original DarOne table",
            plot_titlevspan=0.12,
            plot_titlefontsize=13,
        )
        savefig(matrix, "$stem-palatability.pdf")

        supplement || return nothing
        # Pico combines Pro, Syn and both PicoEuk classes. Diazo and Tricho are absent.
        biomass = [
            "Pico" => 21:24,
            "Cocco" => 25:29,
            "Diatom" => 35:43,
            "Dino" => 44:51,
            "Zoo" => 52:67,
            "Bact" => 68:70,
        ]
        pools = [names[i] => i:i for i in 1:20]
        for (name, groups, layout) in
            (("biomass", biomass, (3, 2)), ("pools", pools, (5, 4)))
            panels = [
                difference_panel(field(native, rows), field(model, rows), label; maps...)
                for (label, rows) in groups
            ]
            quantity = name == "biomass" ? "Plankton carbon" : "Nonliving pools"
            title = "$quantity   |   $heading\nDarwin.jl minus DarOne, relative to DarOne\n$note"
            page = plot(
                panels...;
                layout,
                size=(480 * layout[2], 285 * layout[1] + 90),
                plot_title=title,
                plot_titlefontsize=12,
                plot_titlevspan=0.10,
            )
            savefig(page, "$stem-$name.pdf")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 ||
        (length(ARGS) == 2 && ARGS[2] == "--supplement") ||
        error("Usage: julia --project=paper paper/figures.jl RESULTS.nc [--supplement]")
    figures(first(ARGS); supplement=length(ARGS) == 2)
end
