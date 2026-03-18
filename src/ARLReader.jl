module ARLReader

using Dates
using Statistics

export ARLFile, GridTup, RecordInfo
export read_arl, load_field, available_levels, available_variables
export vapor_press, dewpoint, rh_from_q, pottemp, wind_from_components

# ── Types ─────────────────────────────────────────────────────────────────

struct GridTup
    lats::Vector{Float64}
    lons::Vector{Float64}
end

mutable struct RecordInfo
    y::Int
    m::Int
    d::Int
    h::Int
    fc::Int
    lvl::Float64
    grid::String
    name::String
    exp::Int
    prec::Float64
    initval::Float64
end

"""
    ARLFile

Handle to a parsed ARL meteorological data file. Provides access to grid
information, available levels/variables, and data fields.

Create with [`read_arl`](@ref).
"""
mutable struct ARLFile
    fname::String
    indexinfo::RecordInfo
    headerinfo::Dict{String, Any}
    levels::Dict{Int, Dict{String, Any}}
    grid::GridTup
    resolution::Float64
    recs_per_timestep::Int
    index_record_num::Int
end

# ── Meteorological utilities ──────────────────────────────────────────────

"""
    vapor_press(p, mr)

Calculate water vapor partial pressure from total pressure `p` and mixing ratio `mr`.
"""
vapor_press(p, mr) = p * mr / (0.621980 + mr)

"""
    dewpoint(e)

Calculate dewpoint temperature (°C) from vapor pressure `e` (hPa).
"""
function dewpoint(e)
    val = log(e / 6.112)
    return (243.5 * val) / (17.67 - val)
end

"""
    rh_from_q(p, q, tK)

Calculate relative humidity (%) from pressure `p` (hPa), specific humidity `q`,
and temperature `tK` (Kelvin).
"""
function rh_from_q(p, q, tK)
    e_sat = 6.112 * exp(17.67 * (tK - 273.15) / (tK - 29.65))
    w_sat = 0.621980 * e_sat / (p - e_sat)
    return 100 * q / ((1 - q) * w_sat)
end

"""
    pottemp(tK, p)

Calculate potential temperature (K) from temperature `tK` (K) and pressure `p` (hPa).
"""
pottemp(tK, p) = tK * (1000.0 / p)^0.286

"""
    wind_from_components(u, v)

Calculate wind direction (degrees from north) and speed from u/v components.
Returns `(direction, speed)`.
"""
function wind_from_components(u, v)
    wdir = 90.0 .- (atan.(-v, -u) .* 180.0 ./ π)
    wdir[wdir .< 0] .+= 360.0
    wvel = sqrt.(u .* u .+ v .* v)
    return wdir, wvel
end

# ── Internal binary format parsing ────────────────────────────────────────

function split_format(fmtstring, s)
    s_str = String(s)
    result = []
    current_pos = 1

    for fmt_orig in split(fmtstring, ",")
        fmt = strip(fmt_orig)
        isempty(fmt) && continue

        code_char = fmt[1]
        length_str = fmt[2:end]
        isempty(length_str) && continue

        length_val = try
            parse(Int, length_str)
        catch
            continue
        end

        if current_pos + length_val - 1 > length(s_str)
            break
        end

        value = s_str[current_pos:current_pos+length_val-1]
        current_pos += length_val

        try
            if code_char == 's'
                push!(result, strip(value))
            elseif code_char == 'i'
                cleaned = strip(value)
                push!(result, (isempty(cleaned) || !all(c -> isdigit(c) || c == '-', cleaned)) ? 0 : parse(Int, cleaned))
            elseif code_char == 'f'
                cleaned = strip(value)
                push!(result, (isempty(cleaned) || !all(c -> isdigit(c) || c in ['-', '.', 'E', '+'], cleaned)) ? 0.0 : parse(Float64, cleaned))
            end
        catch
            push!(result, code_char == 's' ? "" : code_char == 'i' ? 0 : 0.0)
        end
    end

    return result
end

function convertindexlist(l)
    return RecordInfo(l[1], l[2], l[3], l[4], l[5], l[6],
                      string(l[7]), string(l[8]), l[9], l[10], l[11])
end

function indexLen(headerinfo)
    rec_length = (headerinfo["Nx"] * headerinfo["Ny"]) + 50
    index_len = rec_length
    if haskey(headerinfo, "headerlength") && headerinfo["headerlength"] > (headerinfo["Nx"] * headerinfo["Ny"])
        index_header_bytes = headerinfo["headerlength"] - 108
        num_index_records = ceil(index_header_bytes / rec_length)
        index_len += num_index_records * rec_length
    end
    return Int64(index_len)
end

function calc_no_within_ts(levels, lvl, varname)
    steps = 0
    for i in keys(levels)
        if lvl == levels[i]["level"]
            vars = [v[1] for v in levels[i]["vars"]]
            if varname in vars
                var_idx = findfirst(isequal(varname), vars)
                steps += var_idx - 1
            end
            break
        end
        steps += length(levels[i]["vars"])
    end
    return steps
end

function calc_index(indexinfo, headerinfo, levels, day, hour, lvl, varname, recs_per_timestep)
    rec_length = (headerinfo["Nx"] * headerinfo["Ny"]) + 50
    index_record_length = indexLen(headerinfo)

    if !(headerinfo["source"] in ["ERA5", "GFSG", "GFSQ", "GDAS"])
        error("Source type '$(headerinfo["source"])' is not supported")
    end

    total_vars_before = 0
    var_position = 0
    level_found = false

    for level_idx in sort(collect(keys(levels)))
        level_data = levels[level_idx]
        if level_data["level"] == lvl
            vars = [v[1] for v in level_data["vars"]]
            var_idx = findfirst(isequal(varname), vars)
            var_idx === nothing && error("Variable $varname not found at level $lvl")
            var_position = var_idx - 1
            level_found = true
            break
        else
            total_vars_before += length(level_data["vars"])
        end
    end

    level_found || error("Level $lvl not found")

    time_index = (day - indexinfo.d) * 24 + hour - indexinfo.h
    time_index = max(0, time_index)

    time_offset = time_index * recs_per_timestep * rec_length
    index = index_record_length + time_offset + (total_vars_before + var_position) * rec_length

    @assert index >= 0 "Calculated negative index, check your inputs"
    return index
end

function unpack_data(binarray, nx, ny, initval, exp, prec)
    SCALE = Float32(2.0^(7.0 - exp))
    data = zeros(Float32, nx, ny)
    INDX = 0
    VOLD = Float32(initval)

    for j in 1:ny
        row_first_value = nothing
        for i in 1:nx
            v = (Float32(Int(binarray[INDX + 1]) - 127) / SCALE) + VOLD
            data[i, j] = v
            if i == 1
                row_first_value = v
            end
            INDX += 1
            VOLD = v
        end
        if row_first_value !== nothing
            VOLD = row_first_value
        end
    end

    data[abs.(data) .< prec] .= 0.0
    return data
end

function read_data(fname, bin_index, headerinfo)
    rec_length = (headerinfo["Nx"] * headerinfo["Ny"]) + 50
    open(fname, "r") do f
        seek(f, bin_index)
        header_bytes = read(f, 50)
        recinfo = convertindexlist(split_format(
            "i2,i2,i2,i2,i2,i2,s2,s4,i4,f14,f14", header_bytes))
        data_bytes = read(f, rec_length - 50)
        data = unpack_data(convert(Array{UInt8}, data_bytes),
            headerinfo["Nx"], headerinfo["Ny"],
            recinfo.initval, recinfo.exp, recinfo.prec)
        return recinfo, data
    end
end

# ── Public API ────────────────────────────────────────────────────────────

"""
    read_arl(fname) -> ARLFile

Open and parse an ARL packed meteorological data file (ERA5, GFS, GDAS).
Returns an [`ARLFile`](@ref) handle for accessing data fields.

# Example
```julia
arl = read_arl("ERA5_20220421.ARL")
println("Resolution: \$(arl.resolution)°")
println("Grid: \$(arl.headerinfo["Nx"]) x \$(arl.headerinfo["Ny"])")
```
"""
function read_arl(fname)
    open(fname, "r") do f
        content = read(f, 5000)

        index_bytes = content[1:50]
        index_info = split_format("i2,i2,i2,i2,i2,i2,s2,s4,i4,f14,f14", index_bytes)
        while length(index_info) < 11
            push!(index_info, 0)
        end
        indexinfo = convertindexlist(index_info)

        header_bytes = content[51:158]
        header_format = "s4,i3,i2," * repeat("f7,", 12) * "i3,i3,i3,i2,i4"
        header = split_format(header_format, header_bytes)
        while length(header) < 20
            push!(header, 0)
        end

        headerinfo = Dict(
            "source" => header[1],
            "fcth" => header[2],
            "minDatatime" => header[3],
            "griddef" => header[4:min(15, length(header))],
            "Nx" => length(header) > 15 ? header[16] : 360,
            "Ny" => length(header) > 16 ? header[17] : 181,
            "Nz" => length(header) > 17 ? header[18] : 1,
            "Coordzflag" => length(header) > 18 ? header[19] : 0,
            "headerlength" => length(header) > 19 ? header[20] : 0
        )

        if !(headerinfo["source"] in ["GDAS", "GFSG", "GFSQ", "ERA5"])
            @warn "Source type '$(headerinfo["source"])' not explicitly supported, attempting to read anyway"
        end

        resolution = if headerinfo["Nx"] == 720 && headerinfo["Ny"] == 361
            0.5
        elseif headerinfo["Nx"] == 360 && headerinfo["Ny"] == 181
            1.0
        elseif headerinfo["Nx"] == 1440 && headerinfo["Ny"] == 721
            0.25
        else
            0.25
        end

        levels = Dict{Int, Dict{String, Any}}()
        cur = 159
        for ih in 0:(headerinfo["Nz"]-1)
            height_bytes = content[cur:cur+7]
            height_lvl = try parse(Float64, strip(String(height_bytes[1:6]))) catch; 0.0 end
            Nvars = try parse(Int, strip(String(height_bytes[7:8]))) catch; 0 end
            cur += 8

            levels[ih] = Dict("level" => height_lvl, "vars" => [])
            for _ in 1:Nvars
                var_bytes = content[cur:cur+7]
                varname = strip(String(var_bytes[1:4]))
                checksum = strip(String(var_bytes[5:7]))
                cur += 8
                push!(levels[ih]["vars"], (varname, checksum))
            end
        end

        x_min = -180.0
        x_size = headerinfo["Nx"]
        x_delta = 360.0 / x_size
        y_min = -90.0
        y_size = headerinfo["Ny"]
        y_delta = 180.0 / (y_size - 1)

        longitudes = [x_min + (i-1) * x_delta for i in 1:x_size]
        latitudes = [y_min + (i-1) * y_delta for i in 1:y_size]
        grid = GridTup(latitudes, longitudes)

        vars_per_timestep = sum(length(v["vars"]) for v in values(levels))
        index_record_num = 1
        recs_per_timestep = vars_per_timestep + index_record_num

        return ARLFile(fname, indexinfo, headerinfo, levels, grid,
                       resolution, recs_per_timestep, index_record_num)
    end
end

"""
    load_field(arl::ARLFile, day, hour, level, variable; truelon=false)

Read a 2D data field for a given day, hour, vertical level, and variable name.

Returns `(recinfo, grid, data)` where `data` is a `Float32` matrix of size `(Nx, Ny)`.

If `truelon=true`, longitudes are shifted to the range [-180, 180].

# Example
```julia
arl = read_arl("ERA5_20220421.ARL")
recinfo, grid, temp = load_field(arl, 21, 0, 0, "T02M")
```
"""
function load_field(arl::ARLFile, day, hour, level, variable; truelon=false)
    (1 <= day <= 31 && 0 <= hour <= 23) || error("Invalid day=$day or hour=$hour")

    lvl_idx = nothing
    for (k, v) in arl.levels
        if v["level"] == level
            lvl_idx = k
            break
        end
    end
    lvl_idx === nothing && error("Level $level not found")

    varlist = [v[1] for v in arl.levels[lvl_idx]["vars"]]
    variable in varlist || error("Variable $variable not available at level $level. Available: $varlist")

    bin_index = calc_index(arl.indexinfo, arl.headerinfo, arl.levels,
                           day, hour, level, variable, arl.recs_per_timestep)
    recinfo, data = read_data(arl.fname, bin_index, arl.headerinfo)

    if !(recinfo.name == variable && recinfo.d == day && recinfo.h == hour)
        @warn "Record mismatch: got $(recinfo.name) day=$(recinfo.d) hour=$(recinfo.h)"
    end

    local_grid = arl.grid
    if truelon
        data = circshift(data, (-181, 0))
        lons = circshift(arl.grid.lons, -181)
        lons[lons .> 180] .-= 360.0
        local_grid = GridTup(arl.grid.lats, lons)
    end

    return recinfo, local_grid, data
end

"""
    available_levels(arl::ARLFile)

Return a sorted vector of available vertical levels in the file.
"""
function available_levels(arl::ARLFile)
    return sort([v["level"] for v in values(arl.levels)])
end

"""
    available_variables(arl::ARLFile, level)

Return a vector of variable names available at a given vertical level.
"""
function available_variables(arl::ARLFile, level)
    for v in values(arl.levels)
        if v["level"] == level
            return [var[1] for var in v["vars"]]
        end
    end
    error("Level $level not found")
end

end # module
