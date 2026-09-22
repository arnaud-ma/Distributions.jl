using Documenter, Distributions
import Random: AbstractRNG, rand!

makedocs(;
    sitename = "Distributions.jl",
    modules  = [Distributions],
    format   = Documenter.HTML(; prettyurls = get(ENV, "CI", nothing) == "true",
                                 assets = ["assets/favicon.ico"]),
    pages    = [
        "index.md",
        "starting.md",
        "types.md",
        "univariate.md",
        "truncate.md",
        "censored.md",
        "multivariate.md",
        "matrix.md",
        "reshape.md",
        "cholesky.md",
        "mixture.md",
        "product.md",
        "order_statistics.md",
        "convolution.md",
        "fit.md",
        "extends.md",
        "density_interface.md",
    ],
    warnonly = true,
)

deploydocs(;
    repo="github.com/arnaud-ma/Distributions.jl.git",
    devbranch="doc-preview",
    push_preview=true,
)