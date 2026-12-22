using Documenter, PrettyTables, Latexify
using Jexpresso

guides = [
    "Adaptive mesh refinement" => "amr_setup.md",
    "Curved shells and restart" => "sphere_restart.md",
    "North Atlantic on GPUs" => "sphere_jacc.md",
]
pages = [
    "Home" => "index.md",
    "Getting started" => "getting_started.md",
    "Running cases" => "tutorials/running-jexpresso.md",
    "Meshes and restart" => guides,
    "Validation and performance" => "features/performance.md",
    "API reference" => "Jexpresso.md",
    "Best practices" => "features/best-practices.md",
    "User inputs" => "tutorials/user_inputs.md",
    "Creating a case" => "tutorials/newcase.md",
    "Output variables" => "tutorials/define_output_variables.md",
]

# Documenter reads a single source directory. Keep the guides in docs/
# and preserve repository links and edit targets in the rendered manual.
function manual_sources(dest, guides)
    src = joinpath(@__DIR__, "src")
    cp(src, dest)
    for (_, name) in guides
        cp(joinpath(@__DIR__, name), joinpath(dest, name))
    end
    for (dir, _, files) in walkdir(dest), file in files
        endswith(file, ".md") || continue
        page = joinpath(dir, file)
        original = joinpath(src, relpath(page, dest))
        body = read(page, String)
        if isfile(original)
            for (_, name) in guides
                target = replace(relpath(joinpath(dest, name), dir), '\\' => '/')
                body = replace(body, "](../$target)" => "]($target)")
            end
        else
            original = joinpath(@__DIR__, file)
            body = replace(body, "](src/" => "](")
        end
        write(page, "```@meta\nEditURL = $(repr(original))\n```\n\n", body)
    end
end

offline = get(ENV, "DOCUMENTER_OFFLINE", "false") == "true"
options = offline ? (; remotes=nothing) : (;)
html = offline ? (; edit_link=nothing, repolink=nothing, prettyurls=false) : (;)
mktempdir() do tmp
    source = joinpath(tmp, "src")
    manual_sources(source, guides)
    makedocs(;
        source = source,
        sitename = "Jexpresso.jl",
        authors = "Simone Marras, Yassine Tissaoui, Hang Wang",
        format = Documenter.HTML(; size_threshold=nothing, html...),
        modules = [Jexpresso],
        pages = pages,
        doctest = false,
        warnonly = [:cross_references, :missing_docs],
        checkdocs = :exports,
        options...,
    )
end

if !offline
    deploydocs(repo = "github.com/smarras79/Jexpresso.jl.git")
end
