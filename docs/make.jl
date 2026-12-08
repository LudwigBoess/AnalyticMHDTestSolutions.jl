using Documenter
using AnalyticMHDTestSolutions

makedocs(
    sitename = "AnalyticMHDTestSolutions.jl",
    format = Documenter.HTML(),
    modules = [AnalyticMHDTestSolutions],
    pages = [
            "Table of Contents" => "index.md",
            "Install"           => "install.md",
            "Sod Shocks"        => "sod_shocks.md",
            "MHD Shock Tubes"   => "mhd_shocks.md",
            "Sedov-Taylor Blastwave"   => "sedov.md",
            "Contributing"      => "contribute.md",
            "API reference"     => "api.md"
            ]
        )

# Documenter can also automatically deploy documentation to gh-pages.
# See "Hosting Documentation" and deploydocs() in the Documenter manual
# for more information.
deploydocs(
    repo = "github.com/LudwigBoess/AnalyticMHDTestSolutions.jl.git"
)
