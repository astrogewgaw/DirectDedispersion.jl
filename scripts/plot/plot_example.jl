# Regenerates assets/frb010724_dd.png, from the Lorimer burst in test/data.
#
#   julia --project=scripts/plot -e 'using Pkg; Pkg.instantiate()'
#   julia --project=scripts/plot scripts/plot/plot_example.jl
using CairoMakie
using DirectDedispersion

const ROOT = joinpath(@__DIR__, "..", "..")

# FRB 010724, the Lorimer burst: 2 s of Parkes data around the burst. After its
# SIGPROC header come 2000 spectra of 96 channels of 3 MHz, highest first
# (centred at 1516.5 MHz), one every millisecond.
data = read(joinpath(ROOT, "test", "data", "frb010724.fil"))
I = reshape(data[(end - 96 * 2000 + 1):end], 96, :)
fₕ, Δf, δt, dm = 1516.5, 288.0, 1.0e-3, 375.0

# The style shared by the example plots of every *Dedispersion.jl package.
const FG, BG, INK = colorant"#ebfb73", colorant"#271924", colorant"#80d584"
set_theme!(
    theme_dark();
    fonts = (; regular = "JetBrains Mono Regular", bold = "JetBrains Mono Bold"),
)
function styledaxis(pos; kw...)
    return Axis(
        pos;
        titlealign = :left,
        titlesize = 22,
        titlecolor = FG,
        xlabelfont = :bold,
        ylabelfont = :bold,
        xlabelsize = 20,
        ylabelsize = 20,
        xlabelcolor = INK,
        ylabelcolor = INK,
        xticklabelcolor = INK,
        yticklabelcolor = INK,
        backgroundcolor = BG,
        leftspinevisible = true,
        rightspinevisible = true,
        topspinevisible = true,
        bottomspinevisible = true,
        leftspinecolor = FG,
        rightspinecolor = FG,
        topspinecolor = FG,
        bottomspinecolor = FG,
        xgridcolor = (:white, 0.08),
        ygridcolor = (:white, 0.08),
        kw...,
    )
end
styledfigure() = Figure(; size = (750, 500), backgroundcolor = BG)
const COLORMAP = cgrad([BG, INK, FG])

ts = dd(I, fₕ, Δf, δt, dm)

fig = styledfigure()
ax = styledaxis(
    fig[1, 1];
    title = "FRB 010724, via DirectDedispersion.jl",
    xlabel = "Time (in s)",
    ylabel = "Flux (in arb. units)",
)
lines!(ax, (0:(length(ts) - 1)) .* δt, ts; color = FG, linewidth = 1)
save(joinpath(ROOT, "assets", "frb010724_dd.png"), fig; px_per_unit = 3)
println("Peak of ", maximum(ts), " at t = ", (argmax(ts) - 1) * δt, " s")
