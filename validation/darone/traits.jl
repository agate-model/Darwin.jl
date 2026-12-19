include("prepare.jl")
include("build.jl")
include("trait_tables.jl")

function trait_tables(rundir, tracers)
    params = parameters(rundir, "darwin_params.txt", :DARWIN_TRAIT_PARAMS)
    traits = parameters(rundir, "darwin_traits.txt", :DARWIN_TRAITS)
    merge!(traits, parameters(rundir, "darwin_traits.txt", :DARWIN_DEPENDENT_TRAITS))

    # A_PCMAX and PCMAX are already in s⁻¹. Quota inputs survive in the group
    # coefficients even when the fixed-composition model clears the class values.
    groups = Dict{String,Any}()
    groups["GRP_NAMES"] = [strip(s, ['"', ' ']) for s in params["GRP_NAMES"]]
    length(groups["GRP_NAMES"]) == 10 || error("Expected ten plankton groups")
    for key in split("""
        GRP_NPLANK LOGVOL0IND GRP_PHOTO GRP_PRED GRP_PREY GRP_BACTTYPE GRP_AEROBIC GRP_DENIT
        GRP_DIAZO GRP_HASSI GRP_HASPIC GRP_USENO3 GRP_USENO2 GRP_USENH4 GRP_COMBNO
        GRP_TEMPGRAZ GRP_TEMPMORT GRP_TEMPMORT2
    """)
        groups[key] = trait_values(params[key], 10, Int)
    end
    for key in split("""
        A_PCMAX B_PCMAX A_QNMIN B_QNMIN A_VMAXNO3 B_VMAXNO3 A_KSATNO3 B_KSATNO3
        A_KSATNH4FAC A_KSATNO2FAC A_GRAZEMAX B_GRAZEMAX A_MORT A_MORT2
        A_EXPORTFRACMORT A_EXPORTFRACMORT2 A_PHYTOTEMPAE A_GRAZTEMPAE A_HETTEMPAE
        A_R_NC A_R_PC A_R_SIC A_R_FEC A_R_PICPOC A_R_CHLC A_QCARBON B_QCARBON
        A_BIOSINK B_BIOSINK A_KGRAZESAT B_KGRAZESAT A_XMIN A_AMMINHIB
        A_MQYIELD A_CHL2CMAX A_INHIBGEIDER A_ACCLIMTIMESCL
    """)
        groups[key] = trait_values(params[key], 10)
    end

    ids = ["c" * lpad(i, 2, '0') for i in 1:50]
    all(id -> haskey(tracers, id), ids) ||
        error("Missing plankton carbon tracer in $rundir")
    classes = Dict{String,Any}("id" => ids)
    for key in split("""
        GROUP IGROUP ISPHOTO ISPREY ISPRED BACTTYPE ISAEROBIC ISDENIT DIAZO HASSI HASPIC
        USENO3 USENO2 USENH4 COMBNO TEMPGRAZ TEMPMORT TEMPMORT2
    """)
        classes[key] = trait_values(traits[key], 50, Int)
    end
    for key in split("""
        BIOVOL QCARBON PCMAX R_NC R_PC R_FEC R_SIC R_PICPOC R_CHLC
        KSATNO3 KSATNO2 KSATNH4 KSATPO4 KSATSIO2 KSATFET AMMINHIB
        PHYTOTEMPAE GRAZTEMPAE HETTEMPAE CHL2CMIN CHL2CMAX ALPHA_MEAN MQYIELD
        INHIBGEIDER ACCLIMTIMESCL GRAZEMAX KGRAZESAT MORT MORT2 EXPORTFRACMORT
        EXPORTFRACMORT2 BIOSINK BIOSWIM RESPRATE XMIN YIELD YIELDO2
        KSATDOC KSATDON KSATDOP KSATDOFE
    """)
        classes[key] = trait_values(traits[key], 50)
    end

    feeding = Dict{String,Any}("predator" => ids)
    for key in ("PALAT", "ASSEFF", "EXPORTFRACPREYPRED")
        feeding[key] = feeding_rows(traits[key], ids)
    end
    allometry = Dict{String,Any}(
        k => params[k] for k in ("LOGVOLBASE", "LOGVOLINC", "DARWIN_SELECT_KN_ALLOM")
    )
    allometry["DARWIN_EFFECTIVE_KSAT"] = Dict("T" => true, "F" => false)[params["DARWIN_EFFECTIVE_KSAT"]]

    sizes = groups["GRP_NPLANK"]
    order = [(g, i) for g in eachindex(sizes) for i in 1:sizes[g]]
    collect(zip(classes["GROUP"], classes["IGROUP"])) == order ||
        error("Unexpected class order in $rundir")
    check_overrides(classes, feeding, parameters(rundir, "data.traits", :DARWIN_TRAITS))
    return Dict(
        "allometry" => allometry,
        "groups" => groups,
        "classes" => classes,
        "feeding" => feeding,
    )
end

function check_overrides(classes, feeding, overrides)
    for key in ("EXPORTFRACMORT", "EXPORTFRACMORT2", "GRAZEMAX", "MORT2")
        classes[key] == overrides[key] || error("Unexpected $key overrides")
    end
    for key in ("YIELD", "PCMAX", "KSATDOC", "KSATDON", "KSATDOP", "KSATDOFE"), i in 48:50
        classes[key][i] == overrides["$key($i)"] || error("Unexpected $key($i) override")
    end

    # Only PALAT defines a link. Even unpalatable pairs can have nonzero efficiencies.
    palat = feeding["PALAT"]
    for (i, prey) in enumerate(classes["id"]), j in eachindex(feeding["predator"])
        palat[prey][j] == get(overrides, "PALAT($i,$j)", 0.0) ||
            error("Unexpected PALAT($i,$j)")
    end
    return sum(count(>(0), row) for row in values(palat)) == 239 ||
           error("Expected 239 feeding links")
end

function extract_traits(results)
    provenance = Dict{String,Any}()
    tables = map(("stock", "cycling")) do mode
        manifest = joinpath(results, "$mode.toml")
        record = TOML.parsefile(manifest)
        record["build"]["mode"] == mode || error("Wrong build in $manifest")
        get!(provenance, "sources", record["sources"]) == record["sources"] ||
            error("Source revisions differ between runs")
        rundir = joinpath(dirname(results), record["run"])
        for file in ("data.darwin", "data.traits")
            file_hash(joinpath(rundir, file)) == record["namelist_sha256"][file] ||
                error("$file changed since the $mode run")
        end
        provenance[mode] = Dict(
            "manifest_sha256" => file_hash(manifest),
            "darwin_params_sha256" => file_hash(joinpath(rundir, "darwin_params.txt")),
            "darwin_traits_sha256" => file_hash(joinpath(rundir, "darwin_traits.txt")),
        )
        return trait_tables(rundir, record["tracers"])
    end
    first(tables) == last(tables) || error("Stock and cycling traits differ")
    reference = first(tables)
    reference["provenance"] = provenance
    path = joinpath(results, "traits.toml")
    if isfile(path)
        TOML.parsefile(path) == reference ||
            error("Refusing to replace different traits in $path")
    else
        open(path, "w") do io
            return TOML.print(io, reference; sorted=true)
        end
    end
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error(
        "Usage: julia --project=validation/darone validation/darone/traits.jl DIRECTORY"
    )
    directory = realpath(only(ARGS))
    if !isfile(joinpath(directory, "stock.toml"))
        pairs = filter(readdir(directory; join=true)) do dir
            return startswith(basename(dir), "silicon-") && all(
                isfile(joinpath(dir, file)) for file in ("stock.toml", "cycling.toml")
            )
        end
        length(pairs) == 1 || error("Pass the path to one completed silicon-* directory")
        directory = only(pairs)
    end
    path = extract_traits(directory)
    @info "Stock and cycling traits agree" path
end
