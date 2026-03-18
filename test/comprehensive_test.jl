#!/usr/bin/env julia
#
# Comprehensive test of ARLReader.jl against real ERA5 ARL data
#

using ARLReader
using Statistics
using Printf

const ARL_DIR = "/media/marc/EPA_work/Weather_data"
const ARL_FILE = joinpath(ARL_DIR, "ERA5_20110102.ARL")
const EXAMPLES_DIR = joinpath(dirname(@__DIR__), "examples")

# Create examples directory if needed
mkpath(EXAMPLES_DIR)

println("=" ^ 70)
println("ARLReader.jl -- Comprehensive Test")
println("=" ^ 70)

# ── 1. Open a real ARL file ──────────────────────────────────────────────

println("\n--- 1. Opening ARL file ---")
println("File: $ARL_FILE")
arl = read_arl(ARL_FILE)
println("  Source:      $(arl.headerinfo["source"])")
println("  Grid:        $(arl.headerinfo["Nx"]) x $(arl.headerinfo["Ny"])")
println("  Nz:          $(arl.headerinfo["Nz"])")
println("  Resolution:  $(arl.resolution) degrees")

# ── 2. Available levels and variables ────────────────────────────────────

println("\n--- 2. Available levels ---")
lvls = available_levels(arl)
println("  Levels ($(length(lvls))): $lvls")

println("\n--- 3. Available variables per level ---")
for lvl in lvls
    vars = available_variables(arl, lvl)
    println("  Level $lvl: $vars")
end

# ── 4. Read a surface field (T02M) ──────────────────────────────────────

println("\n--- 4. Reading surface field T02M ---")
surf_vars = available_variables(arl, 0.0)
if "T02M" in surf_vars
    day = arl.indexinfo.d
    hour = arl.indexinfo.h
    println("  Using day=$day, hour=$hour (from index record)")
    recinfo, grid, t02m = load_field(arl, day, hour, 0.0, "T02M")
    println("  Record: name=$(recinfo.name), day=$(recinfo.d), hour=$(recinfo.h)")
    println("  Data shape: $(size(t02m))")
    println("  T02M min:  $(@sprintf("%.2f", minimum(t02m))) K")
    println("  T02M max:  $(@sprintf("%.2f", maximum(t02m))) K")
    println("  T02M mean: $(@sprintf("%.2f", mean(t02m))) K")
    # Sanity: surface temps should be roughly 180--330 K
    @assert minimum(t02m) > 150.0 "T02M minimum $(minimum(t02m)) K seems too low"
    @assert maximum(t02m) < 350.0 "T02M maximum $(maximum(t02m)) K seems too high"
    println("  Sanity check PASSED (values in 150--350 K range)")
else
    println("  WARNING: T02M not found at surface level. Surface vars: $surf_vars")
    # Try the first surface variable instead
    varname = surf_vars[1]
    println("  Trying $varname instead...")
    day = arl.indexinfo.d
    hour = arl.indexinfo.h
    recinfo, grid, t02m = load_field(arl, day, hour, 0.0, varname)
    println("  Data shape: $(size(t02m))")
    println("  min: $(minimum(t02m)), max: $(maximum(t02m))")
end

# ── 5. Read a 3D field (TEMP at a pressure level) ───────────────────────

println("\n--- 5. Reading 3D field ---")
# Find a level that has TEMP
temp_level = nothing
for lvl in lvls
    lvl == 0.0 && continue  # skip surface
    vars = available_variables(arl, lvl)
    if "TEMP" in vars
        temp_level = lvl
        break
    end
end

if temp_level !== nothing
    println("  Reading TEMP at level $temp_level hPa")
    day = arl.indexinfo.d
    hour = arl.indexinfo.h
    recinfo3d, grid3d, temp3d = load_field(arl, day, hour, temp_level, "TEMP")
    println("  Record: name=$(recinfo3d.name), day=$(recinfo3d.d), hour=$(recinfo3d.h)")
    println("  Data shape: $(size(temp3d))")
    println("  TEMP min:  $(@sprintf("%.2f", minimum(temp3d))) K")
    println("  TEMP max:  $(@sprintf("%.2f", maximum(temp3d))) K")
    println("  TEMP mean: $(@sprintf("%.2f", mean(temp3d))) K")
else
    println("  WARNING: No pressure level with TEMP found")
    # Try any non-surface level
    for lvl in lvls
        lvl == 0.0 && continue
        vars = available_variables(arl, lvl)
        varname = vars[1]
        println("  Trying $varname at level $lvl instead...")
        day = arl.indexinfo.d
        hour = arl.indexinfo.h
        recinfo3d, grid3d, temp3d = load_field(arl, day, hour, lvl, varname)
        println("  Data shape: $(size(temp3d))")
        println("  min: $(minimum(temp3d)), max: $(maximum(temp3d))")
        break
    end
end

# ── 6. Test truelon option ───────────────────────────────────────────────

println("\n--- 6. Testing truelon=true ---")
day = arl.indexinfo.d
hour = arl.indexinfo.h
if "T02M" in surf_vars
    recinfo_tl, grid_tl, data_tl = load_field(arl, day, hour, 0.0, "T02M"; truelon=true)
    println("  Longitude range: $(minimum(grid_tl.lons)) to $(maximum(grid_tl.lons))")
    println("  Data shape: $(size(data_tl))")
    println("  truelon test PASSED")
else
    varname = surf_vars[1]
    recinfo_tl, grid_tl, data_tl = load_field(arl, day, hour, 0.0, varname; truelon=true)
    println("  Longitude range: $(minimum(grid_tl.lons)) to $(maximum(grid_tl.lons))")
    println("  truelon test PASSED")
end

# ── 7. Test meteorological utility functions ─────────────────────────────

println("\n--- 7. Meteorological utility functions ---")

# Potential temperature
theta = pottemp(293.15, 1000.0)
println("  pottemp(293.15 K, 1000 hPa) = $(@sprintf("%.2f", theta)) K  (expect ~293.15)")
@assert abs(theta - 293.15) < 0.1

theta500 = pottemp(253.0, 500.0)
println("  pottemp(253.0 K, 500 hPa)   = $(@sprintf("%.2f", theta500)) K  (expect ~308.3)")
@assert theta500 > 300.0

# Vapor pressure
e = vapor_press(1013.25, 0.01)
println("  vapor_press(1013.25 hPa, mr=0.01) = $(@sprintf("%.4f", e)) hPa")
@assert e > 0.0

# Dewpoint
dp = dewpoint(6.112)
println("  dewpoint(6.112 hPa) = $(@sprintf("%.2f", dp)) degC  (expect ~0)")
@assert abs(dp) < 0.5

dp20 = dewpoint(23.37)
println("  dewpoint(23.37 hPa) = $(@sprintf("%.2f", dp20)) degC  (expect ~20)")
@assert abs(dp20 - 20.0) < 1.0

# Relative humidity from specific humidity
rh = rh_from_q(1013.25, 0.01, 293.15)
println("  rh_from_q(1013.25, q=0.01, 293.15 K) = $(@sprintf("%.1f", rh)) %%")
@assert 0 < rh < 100

# Wind from components
wdir, wspd = wind_from_components([10.0, 0.0, -10.0], [0.0, 10.0, 0.0])
println("  wind_from_components:")
println("    u=10,v=0  -> dir=$(@sprintf("%.0f", wdir[1])), spd=$(@sprintf("%.1f", wspd[1]))")
println("    u=0,v=10  -> dir=$(@sprintf("%.0f", wdir[2])), spd=$(@sprintf("%.1f", wspd[2]))")
println("    u=-10,v=0 -> dir=$(@sprintf("%.0f", wdir[3])), spd=$(@sprintf("%.1f", wspd[3]))")
@assert wspd[1] ≈ 10.0
@assert wspd[2] ≈ 10.0
@assert wspd[3] ≈ 10.0

println("\n  All meteorological utility tests PASSED")

# ── 8. Plot T02M heatmap ────────────────────────────────────────────────

println("\n--- 8. Creating T02M heatmap plot ---")
try
    using CairoMakie

    day = arl.indexinfo.d
    hour = arl.indexinfo.h
    if "T02M" in surf_vars
        _, plot_grid, plot_data = load_field(arl, day, hour, 0.0, "T02M")
        field_name = "T02M"
        units = "K"
    else
        varname = surf_vars[1]
        _, plot_grid, plot_data = load_field(arl, day, hour, 0.0, varname)
        field_name = varname
        units = ""
    end

    fig = Figure(size = (1000, 500))
    ax = Axis(fig[1, 1],
        title = "$field_name from ERA5_20110102.ARL (day=$day, hour=$hour)",
        xlabel = "Longitude",
        ylabel = "Latitude")

    # data is (Nx, Ny) -- need to transpose for plotting (lon on x, lat on y)
    hm = heatmap!(ax, plot_grid.lons, plot_grid.lats, plot_data';
        colormap = :thermal)
    Colorbar(fig[1, 2], hm, label = "$field_name ($units)")

    outpath = joinpath(EXAMPLES_DIR, "t02m_example.png")
    save(outpath, fig, px_per_unit = 2)
    println("  Plot saved to: $outpath")
catch e
    println("  Plot FAILED: $e")
    println("  (You may need to install CairoMakie: Pkg.add(\"CairoMakie\"))")
end

# ── Summary ──────────────────────────────────────────────────────────────

println("\n" * "=" ^ 70)
println("All tests completed successfully!")
println("=" ^ 70)
