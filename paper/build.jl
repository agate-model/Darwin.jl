include(joinpath(@__DIR__, "..", "validation", "darone", "prepare.jl"))
include(joinpath(@__DIR__, "..", "validation", "darone", "build.jl"))

const TILE_WIDTH = 16
const STEP_SECONDS = 900
const MODEL_YEAR = 360 * 86400

function configure_boxes(input)
    # Snapshot at iteration 1, plus the initial and final states in record format.
    data = joinpath(input, "data")
    replace_once(data, " nenditer=2880,", " nenditer=2,")
    for key in ("deltaTmom", "deltaTtracer", "deltaTClock")
        replace_once(data, Regex("(?m)^ $key *=10800[.],"), " $key=$STEP_SECONDS.,")
    end
    for key in ("pChkptFreq", "chkptFreq", "dumpFreq", "taveFreq", "monitorFreq")
        replace_once(data, Regex("(?m)^ $key *= 31104000[.],"), " $key=0.,")
    end
    replace_once(data, "dumpInitAndLast=.FALSE.", "dumpInitAndLast=.TRUE.")
    replace_once(data, "delX=1.E0,", "delX=$TILE_WIDTH*1.E0,")
    replace_once(data, "delY=1.E0,", "delY=$TILE_WIDTH*1.E0,")
    replace_once(data, "readBinaryPrec= 32,", "readBinaryPrec= 64,")
    replace_once(data, "writeBinaryPrec= 32,", "writeBinaryPrec= 64,")
    replace_once(
        data, "&PARM05", "&PARM05\n hydrogThetaFile='theta.bin',\n checkIniTemp=.FALSE.,"
    )
    replace_once(
        joinpath(input, "data.exf"), "exf_iprec         = 32", "exf_iprec         = 64"
    )
    replace_once(joinpath(input, "data.pkg"), "useMNC=.TRUE.", "useMNC=.FALSE.")
    open(joinpath(input, "data.diagnostics"), "w") do io
        println(io, "&diagnostics_list")
        for (stream, name) in enumerate(("step", "forcing"))
            println(io, " filename($stream) = '$name',")
            # One snapshot at step 1. Its repeat period exceeds the entire run.
            println(io, " frequency($stream) = -$(20 * MODEL_YEAR).,")
            println(io, " timePhase($stream) = $STEP_SECONDS.,")
        end
        for i in 1:101
            println(io, " fields($i,1) = '$(tracer_field(i))',")
        end
        println(io, " fields(1,2) = 'PAR',")
        println(io, " fields(2,2) = 'THETA',")
        return println(io, "/\n&DIAG_STATIS_PARMS\n diagst_mnc=.FALSE.,\n/")
    end

    # Match the closed Follett2022 boxes. The supplied PAR is already in-water.
    path = joinpath(input, "data.darwin")
    replace_once(
        path,
        " &DARWIN_FORCING_PARAMS",
        " &DARWIN_FORCING_PARAMS\n windconst=0.0,\n PARfile='light.bin',\n PARperiod=0.0,",
    )
    replace_once(
        path, " &DARWIN_PARAMS", " &DARWIN_PARAMS\n katten_w=0.0,\n katten_Chl=0.0,"
    )
    replace_once(path, "darwin_chlInitBalanced= .TRUE.", "darwin_chlInitBalanced=.FALSE.")
    replace_once(path, "diaz_ini_fac= 0.1,", "diaz_ini_fac=1.0,")
    replace_once(path, "alpfe= 1.0,", "alpfe=0.0,")
    occursin("\n scav_rat=0.0,", read(path, String)) || error("Expected zero scavenging")
    replace_once(
        joinpath(input, "data.traits"),
        " &DARWIN_TRAITS ",
        " &DARWIN_TRAITS\n BIOSINK=50*0.0,",
    )

    path = joinpath(input, "data.ptracers")
    replace_once(
        path, " PTRACERS_Iter0= 0,", " PTRACERS_Iter0= 0,\n PTRACERS_useRecords=.TRUE.,"
    )
    replace_once(path, r"(?m)^(?: PTRACERS_ref\(.*\n)+", "")
    files = [" PTRACERS_initialFile($i) = 'tr$i.bin'," for i in 1:101]
    return replace_once(path, r"(?m)^ PTRACERS_initialFile\(  1:70\).*", join(files, "\n"))
end

function build_boxes(directory)
    prepare(directory)
    root = joinpath(abspath(directory), "darwin3")
    config = joinpath(root, "verification", DarOne.base_configuration)
    code = joinpath(config, "code")
    withenv("DARONE_MITGCM_PATH" => root) do
        DarOne.darwin_root()
        update_cog(joinpath(root, "tools", "darwin", "cogapp", "cogapp.py"))
        file = joinpath(code, "darwin_plankton.F")
        check_mask(file, 0)
        DarOne.hold_nutrients_constant(ones(Int, length(MASK_NAMES)), file)
        check_mask(file, 1)
        DarOne.update_grid_size(TILE_WIDTH, TILE_WIDTH, joinpath(code, "SIZE.h"))
        replace_once(
            joinpath(code, "DARWIN_OPTIONS.h"),
            r"(?m)^#undef DARWIN_ALLOW_DENIT$",
            "#define DARWIN_ALLOW_DENIT",
        )
        # Keep conservation calculations intact but only write the initial budget.
        # Disabling DARWIN_ALLOW_CONS breaks the pinned carbon surface fluxes.
        replace_once(
            joinpath(root, "pkg", "darwin", "darwin_cons.F"),
            "      IF ( myProcId.EQ.0 .AND. myThid.EQ.1 ) THEN",
            "      IF ( myIter.EQ.nIter0 .AND. myProcId.EQ.0\n     &     .AND. myThid.EQ.1 ) THEN",
        )
        configure_scalar_light(root, config; trace_state=false)
        cd(pwd()) do
            return DarOne.build(DarOne.base_configuration)
        end
        return check_mask(joinpath(config, "build", "darwin_plankton.f"), 1)
    end
    input = joinpath(config, "input")
    configure_boxes(input)
    metadata = reference_inputs(input)
    path = joinpath(directory, "reference.toml")
    metadata["sources"] = TOML.parsefile(path)["sources"]
    metadata["batch_size"] = TILE_WIDTH^2
    open(path, "w") do io
        return TOML.print(io, metadata; sorted=true)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("Usage: julia --project=paper paper/build.jl NEW_DIRECTORY")
    build_boxes(only(ARGS))
end
