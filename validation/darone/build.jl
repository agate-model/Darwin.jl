import DarOne
import SHA
import TOML

const MASK_NAMES = split(
    "DIC NO3 NO2 NH4 PO4 SiO2 FeT DOC DON DOP DOFe PIC POC PON POP POSi POFe ALK O2"
)

file_hash(path) = bytes2hex(open(SHA.sha256, path))

function update_cog(path)
    # Python 3.12 removed imp. Its new_module function just called types.ModuleType.
    source = replace(
        read(path, String),
        "hashlib, imp, os" => "hashlib, types, os",
        "imp.new_module('cog')" => "types.ModuleType('cog')",
        "reNonEmptyLines = re.compile(\"" => "reNonEmptyLines = re.compile(r\"",
    )
    return write(path, source)
end

function check_mask(file, multiplier)
    # DarOne edits by line number. Verify each assignment, including the source tracer.
    pattern = r"(?m)^[ \t]*gTr\(i(\w+)\) *= *gTr\(i\1\) *\* *(\d+) *$"
    rows = [(m[1], parse(Int, m[2])) for m in eachmatch(pattern, read(file, String))]
    return rows == [(name, multiplier) for name in MASK_NAMES] || error("Unexpected nutrient mask in $file")
end

function replace_once(path, pattern, replacement)
    source = read(path, String)
    count(pattern, source) == 1 || error("Expected one match for $pattern in $path")
    return write(path, replace(source, pattern => replacement))
end

function configure_scalar_light(root, config; trace_state=true)
    # Darwin3 requires RADTRANS at runtime whenever it was compiled in.
    replace_once(joinpath(config, "code", "packages.conf"), r"(?m)^radtrans\r?\n", "")
    input = joinpath(config, "input")
    replace_once(joinpath(input, "data.pkg"), r"(?m)^ *useRADTRANS *=.*\n", "")
    # Replace the spectral diagnostics in stream 4 with the in-water PAR.
    replace_once(
        joinpath(input, "data.diagnostics"),
        r"(?m)^(?: *fields\( *\d+,4\) = .*\n)+",
        "  fields(  1,4) = 'PAR     ',\n",
    )

    trace_state || return nothing
    # Balanced initialisation calls the light routine with diagnostics disabled.
    path = joinpath(root, "pkg", "darwin", "darwin_light.F")
    marker = "#endif /* not ALLOW_RADTRANS */"
    trace = """
          WRITE(*,'(A,I8,*(1X,ES25.16E3))') 'DARONE_LIGHT ', myIter,
         &  myTime, PAR(1,1,1),
         &  (Ptracer(1,1,1,bi,bj,jp),jp=1,nDarwin)
    """
    return replace_once(path, marker, trace * marker)
end

function build_reference(directory, mode)
    mode in ("stock", "cycling", "scalar-light") ||
        error("Expected stock, cycling or scalar-light")
    source = joinpath(abspath(directory), "darwin3")
    root = joinpath(abspath(directory), mode)
    ispath(root) && error("Build directory already exists: $root")
    config = joinpath("verification", DarOne.base_configuration)

    # DarOne.build empties its build directory. Only build in fresh, local clones.
    for path in ("", config)
        src, dst = joinpath(source, path), joinpath(root, path)
        run(`git -c advice.detachedHead=false clone --quiet --no-hardlinks $src $dst`)
    end
    withenv("DARONE_MITGCM_PATH" => root) do
        DarOne.darwin_root()
        cog = joinpath(root, "tools", "darwin", "cogapp", "cogapp.py")
        update_cog(cog)
        file = joinpath(root, config, "code", "darwin_plankton.F")
        check_mask(file, 0)
        if mode != "stock"
            DarOne.hold_nutrients_constant(ones(Int, length(MASK_NAMES)), file)
            check_mask(file, 1)
        end
        mode == "scalar-light" && configure_scalar_light(root, joinpath(root, config))
        build = mkdir(joinpath(root, config, "build"))
        cd(pwd()) do
            return DarOne.build(DarOne.base_configuration)
        end
        check_mask(joinpath(build, "darwin_plankton.f"), mode == "stock" ? 0 : 1)
        # genmake.log and Makefile retain the compiler version and flags.
        files = (
            "darwin_plankton.f",
            "darwin_check.f",
            "mitgcmuv",
            "genmake.log",
            "Makefile",
            relpath(cog, build),
        )
        hashes = Dict(f => file_hash(joinpath(build, f)) for f in files)
        if mode == "scalar-light"
            hashes["darwin_light.f"] = file_hash(joinpath(build, "darwin_light.f"))
            hashes["../code/packages.conf"] = file_hash(
                joinpath(build, "../code/packages.conf")
            )
        end
        open(joinpath(build, "build.toml"), "w") do io
            return TOML.print(io, Dict("mode" => mode, "sha256" => hashes); sorted=true)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error(
        "Usage: julia --project=validation/darone validation/darone/build.jl DIRECTORY"
    )
    for mode in ("stock", "cycling")
        build_reference(only(ARGS), mode)
    end
end
