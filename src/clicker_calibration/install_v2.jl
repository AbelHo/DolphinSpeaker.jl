# Automatic profile install (T17; plan "User decisions": always install, provisional when acceptance fails, never
# overwrite). Registry layout: docs/calibrate_rig_contract.md §3 (registry 2.1 in registry_v2_1.json beside the
# untouched 1.0 registry_v2.json; CLICKER_REGISTRY_V2 = file or directory). The ONLY edit of an existing entry is
# closing the valid_until of the previous open-ended entry for the same rig + setting (+ camera key); every registry
# write is preceded by a backup (registry_backups/) and logged (registry_changes.log, one JSON object per line).
# Included inside ClickerCalibration (read_json, write_json, sha256_file, load_calibration_2, Dates). Definitions only.

const _INST_REGISTRY_V2_1_SCHEMA = "clicker-profile-registry/2.1"   # same value as T20's CLICKER_REGISTRY_V2_1_SCHEMA
const CLICKER_REGISTRY_V2_1_KEYS = ("rig_id", "setting_id", "camera_key", "setting_match", "valid_from", "valid_until",
    "file", "sha256", "status", "reasons", "note", "source", "installed")

_inst_default_dir() = joinpath(@__DIR__, "calibrations")

"""
    registry_location_v2_1(registry=nothing) -> (; mode, dir, v1_path, v2_1_path)

Where the registries are (contract §3.1). `registry` (or else `ENV["CLICKER_REGISTRY_V2"]`, else the installed
`calibrations/` directory) is a directory (`registry_v2.json` and `registry_v2_1.json` inside, each optional) or a
single file (only that file; its schema decides whether it is 1.0 or 2.1; a file that does not exist yet is a new 2.1
registry). Profile files live next to the registry file that lists them.
"""
function registry_location_v2_1(registry=nothing)
    loc = something(registry, get(ENV, "CLICKER_REGISTRY_V2", nothing), _inst_default_dir())
    loc = abspath(String(loc))
    if isdir(loc) || endswith(loc, "/")
        return (mode=:dir, dir=loc, v1_path=joinpath(loc, "registry_v2.json"), v2_1_path=joinpath(loc, "registry_v2_1.json"))
    end
    schema = isfile(loc) ? get(read_json(loc), "schema_version", nothing) : _INST_REGISTRY_V2_1_SCHEMA
    schema == CLICKER_V2_REGISTRY_SCHEMA && return (mode=:file, dir=dirname(loc), v1_path=loc, v2_1_path=nothing)
    schema == _INST_REGISTRY_V2_1_SCHEMA && return (mode=:file, dir=dirname(loc), v1_path=nothing, v2_1_path=loc)
    error("The registry file $loc has an unknown schema ($(something(schema, "none"))).")
end

"""Setting id of a GoPro stabilisation mode (contract §2.3)."""
function setting_id_from_eis_mode(mode)
    k = _v2_eis_key(mode)
    k == "off" && return "off"
    k == "hs boost" && return "hs_boost"
    k == "hs eis" && return "hs_eis"
    return replace(k, r"[^a-z0-9]+" => "_")
end

"""A 1.0 entry lifted to 2.1 keys (contract §3.3)."""
lift_registry_entry_v2_1(e) = Dict{String,Any}("rig_id" => "gopro_d3_" * string(e["device"]),
    "setting_id" => setting_id_from_eis_mode(e["eis_mode"]), "camera_key" => e["CASN"] === nothing ? nothing : string(e["CASN"]),
    "setting_match" => Dict{String,Any}("eis_mode" => e["eis_mode"], "zfov_deg" => e["zfov_deg"]),
    "valid_from" => e["valid_from"], "valid_until" => e["valid_until"], "file" => e["file"], "sha256" => e["sha256"],
    "status" => e["status"], "reasons" => String[], "note" => get(e, "note", ""), "source" => get(e, "source", nothing),
    "installed" => nothing)

function _inst_read_v2_1(path)
    raw = read_json(path)
    get(raw, "schema_version", nothing) == _INST_REGISTRY_V2_1_SCHEMA || error("$path is not a $_INST_REGISTRY_V2_1_SCHEMA registry")
    entries = get(raw, "profiles", nothing)
    entries isa AbstractVector || error("Registry $path has no \"profiles\" list")
    for (i, e) in enumerate(entries)
        miss = [k for k in CLICKER_REGISTRY_V2_1_KEYS if !haskey(e, k)]
        isempty(miss) || error("Registry $path entry $i is missing $(join(miss, ", "))")
        e["status"] in ("fitted", "provisional", "superseded") || error("Registry $path entry $i: status must be fitted, provisional or superseded")
        e["status"] == "superseded" && !haskey(e, "superseded_by") && error("Registry $path entry $i is superseded but has no superseded_by")
        _v2_registry_edge(e["valid_from"]); _v2_registry_edge(e["valid_until"])
    end
    return raw
end

"""
    registry_entries_v2_1(registry=nothing) -> Vector{NamedTuple}

Every entry of the 1.0 and 2.1 registries at `registry_location_v2_1(registry)`, as `(entry, lifted, origin, index,
path)`: `lifted` has 2.1 keys, `origin` is `:v1` or `:v2_1`, `index` the position in its file, `path` the profile file.
"""
function registry_entries_v2_1(registry=nothing)
    loc = registry_location_v2_1(registry)
    out = NamedTuple[]
    if loc.v1_path !== nothing && isfile(loc.v1_path)
        for (i, e) in enumerate(load_registry_v2(loc.v1_path))
            push!(out, (entry=e, lifted=lift_registry_entry_v2_1(e), origin=:v1, index=i, path=joinpath(dirname(loc.v1_path), e["file"])))
        end
    end
    if loc.v2_1_path !== nothing && isfile(loc.v2_1_path)
        for (i, e) in enumerate(_inst_read_v2_1(loc.v2_1_path)["profiles"])
            push!(out, (entry=e, lifted=e, origin=:v2_1, index=i, path=joinpath(dirname(loc.v2_1_path), e["file"])))
        end
    end
    return out
end

"""False for an entry superseded by a later install of the same campaign; such entries are never selected."""
registry_entry_active_v2_1(e) = string(get(e isa NamedTuple ? e.lifted : e, "status", "")) != "superseded"

_inst_same_camera(a, b) = a === nothing || b === nothing || string(a) == string(b)
_inst_from(e) = something(_v2_registry_edge(e["valid_from"]), Date(1, 1, 1))
_inst_until(e) = something(_v2_registry_edge(e["valid_until"]), Date(9999, 12, 31))
_inst_overlap(a, b) = _inst_from(a) <= _inst_until(b) && _inst_from(b) <= _inst_until(a)

"""
    registry_overlaps_v2_1(entries) -> Vector{Tuple}

Pairs of ACTIVE entries (lifted 2.1 dicts; superseded ones are ignored) with the same rig, setting and camera key
(null matches any) whose validity windows overlap: selection is not unique for dates in both. Empty for a healthy registry.
"""
function registry_overlaps_v2_1(entries)
    E = [e isa NamedTuple ? e.lifted : e for e in entries if registry_entry_active_v2_1(e)]
    out = Tuple[]
    for i in eachindex(E), j in eachindex(E)
        i < j || continue
        a, b = E[i], E[j]
        a["rig_id"] == b["rig_id"] && a["setting_id"] == b["setting_id"] && _inst_same_camera(a["camera_key"], b["camera_key"]) &&
            _inst_overlap(a, b) && push!(out, (a["file"], b["file"]))
    end
    return out
end

"""
    previous_profile_v2_1(; rig_id, setting_id, camera_key=nothing, before, registry=nothing) -> Union{String,Nothing}

The rig's previous installed profile for the acceptance rotation check (acceptance_v1.json): the entry of the same rig
and camera valid on the day before `before` in the same setting; else the most recent entry of the same rig and camera,
in any setting, whose `valid_from` is before `before`. `nothing` when the rig has none. The file's sha256 is checked.
"""
function previous_profile_v2_1(; rig_id, setting_id, camera_key=nothing, before, registry=nothing)
    day = _v2_registry_date(before)
    all_ = [x for x in registry_entries_v2_1(registry) if registry_entry_active_v2_1(x) && x.lifted["rig_id"] == rig_id &&
        _inst_same_camera(x.lifted["camera_key"], camera_key) && _inst_from(x.lifted) < day]
    same = [x for x in all_ if x.lifted["setting_id"] == setting_id && _v2_registry_contains(x.lifted, day - Day(1))]
    pick = !isempty(same) ? last(sort(same; by=x -> _inst_from(x.lifted))) :
        isempty(all_) ? nothing : last(sort(all_; by=x -> _inst_from(x.lifted)))
    pick === nothing && return nothing
    isfile(pick.path) || error("The previous profile $(pick.path) listed in the registry is missing.")
    sha256_file(pick.path) == pick.lifted["sha256"] || error("The previous profile $(pick.path) differs from its registry sha256.")
    return pick.path
end

_inst_stamp() = Dates.format(Dates.now(Dates.UTC), "yyyymmddTHHMMSS.sss") * "Z"

function _inst_backup(path, dir)
    isfile(path) || return nothing
    bdir = mkpath(joinpath(dir, "registry_backups"))
    dest = joinpath(bdir, replace(basename(path), ".json" => "") * "." * _inst_stamp() * ".json")
    cp(path, dest)
    return dest
end

function _inst_log(dir, record)
    open(joinpath(dir, "registry_changes.log"), "a") do io
        JSON.print(io, json_safe(record)); println(io)
    end
end

function _inst_validate_profile(path)
    p = read_json(path)
    if string(get(p, "schema_version", "")) == "clicker-physical-calibration/2.1"
        isdefined(@__MODULE__, :load_calibration_2_1) || error("A schema-2.1 profile needs calibration_v2_1.jl (T20) to be loaded.")
        getfield(@__MODULE__, :load_calibration_2_1)(path)
    else
        load_calibration_2(path)
    end
    return p
end

# ---- registry transaction (C01, review 2026-12-01). Portable (Linux/macOS/Windows), no journal: ONE lock file in the
# registry directory held from planning to commit, the profile name reserved with an exclusive create, and every
# registry file changed by ONE atomic replace (temp file + rename). Recovery is a plain message (stale lock) or
# installing again (a close of a 1.0 entry interrupted after the new 2.1 entry: see install_profile_v2_1).
const INSTALL_LOCK_NAME = "registry.lock"
const INSTALL_LOCK_WAIT_S = Ref(60.0)

"""Create `path` only when it does not exist (O_CREAT|O_EXCL; atomic on every OS). True when this call created it."""
function _inst_exclusive_create(path, content="")
    f = try
        Base.Filesystem.open(path, Base.Filesystem.JL_O_CREAT | Base.Filesystem.JL_O_EXCL | Base.Filesystem.JL_O_WRONLY, 0o644)
    catch err
        err isa Base.IOError && err.code == Base.UV_EEXIST && return false
        rethrow()
    end
    try
        write(f, content)
    finally
        close(f)
    end
    return true
end

"""
    _inst_with_registry_lock(f, dir; active=true)

Run `f()` while holding `<dir>/registry.lock` (every install into this registry directory, from any checkout or
process, takes the same lock). Waits up to `INSTALL_LOCK_WAIT_S[]` seconds, then stops with a plain message naming
the lock file (a lock left by a crash is deleted by hand). `active=false` (a dry run) takes no lock.
"""
function _inst_with_registry_lock(f, dir; active::Bool=true)
    active || return f()
    mkpath(dir)
    path = joinpath(dir, INSTALL_LOCK_NAME)
    me = JSON.json(Dict("pid" => getpid(), "host" => gethostname(), "time_utc" => string(Dates.now(Dates.UTC)) * "Z"))
    t0 = time()
    while !_inst_exclusive_create(path, me)
        if time() - t0 > INSTALL_LOCK_WAIT_S[]
            who = try JSON.parse(read(path, String)) catch; Dict() end
            error("Another install is changing the calibration registry in $dir right now (lock file $path, made by process " *
                "$(get(who, "pid", "?")) on $(get(who, "host", "?")) at $(get(who, "time_utc", "?"))). Wait a minute and try again. " *
                "If no other install is running (for example after a crash or a power cut), delete $path and try again.")
        end
        sleep(0.25)
    end
    try
        return f()
    finally
        rm(path; force=true)
    end
end

"""Write `obj` as JSON to `path` by ONE atomic replace (a temp file in the same folder, then rename over `path`)."""
function _inst_replace_json(path, obj)
    tmp = path * ".new." * string(getpid())
    try
        write_json(tmp, obj)
        Base.Filesystem.rename(tmp, path)
    catch
        rm(tmp; force=true)
        rethrow()
    end
    return path
end

"""Close the 1.0 (or 2.1) entry `x` at `until` by one atomic replace of its registry file (backup + log first)."""
function _inst_close_entry!(loc, x, until, stamp, reason)
    reg = x.origin == :v1 ? loc.v1_path : loc.v2_1_path
    raw = read_json(reg)
    e = raw["profiles"][x.index]
    e["file"] == x.lifted["file"] && e["valid_until"] === nothing || error("Registry $reg changed while installing; nothing was closed.")
    e["valid_until"] = string(until)
    b = _inst_backup(reg, dirname(reg))
    _inst_replace_json(reg, raw)
    _inst_log(dirname(reg), Dict("time_utc" => stamp, "action" => "close_valid_until", "registry" => reg, "file" => e["file"],
        "valid_until" => e["valid_until"], "reason" => reason, "backup" => b))
    return (Dict{String,Any}("file" => e["file"], "registry" => reg, "index" => x.index, "valid_until_before" => nothing,
        "valid_until_after" => string(until)), b)
end

"""
    install_profile_v2_1(candidate_path; rig_id, setting_id, camera_key, setting_match, valid_from, status,
        reasons=String[], note="", campaign=nothing, acceptance_path=nothing, registry=nothing, dry_run=false,
        out_path=nothing) -> Dict

Install a candidate profile (a fit's `calibration_v2.json`, never edited) as a NEW file in the registry directory and a
NEW entry in the 2.1 registry (contract §3), whatever its `status` ("fitted" or "provisional", with `reasons`).
- File name `<rig_id>__<setting_id>__<yyyymmdd of valid_from>.json`; when that name is taken (a same-campaign
  revision, or an unlisted file) the next free `__r2`, `__r3`, ... Existing files are never replaced or deleted.
- The installed file is the candidate plus `valid_from`, `valid_until = null` and an `install` block (status,
  reasons, source and acceptance sha256). It must load with `load_calibration_2` (or T20's 2.1 loader).
- The previous open-ended entry of the same rig + setting (+ camera key) that starts before `valid_from` gets
  `valid_until = valid_from - 1 day` (in registry_v2.json or registry_v2_1.json): the only edit of an existing entry.
  Any other overlap (an entry starting on or after `valid_from`, a closed window reaching past it) is refused,
  with a plain message, before anything is written. The same candidate with the same verdict (source and acceptance
  sha256, status, reasons, rig, setting, date) installed twice is a no-op.
- **Same campaign again** (acceptance re-run after a remount declaration or a bug fix): the ACTIVE 2.1 entries of
  this rig + setting (+ camera key) with the same `campaign` get `status = "superseded"`, `superseded_by` (the new
  file) and `superseded_utc`, and are never selected again. The new profile gets the next revision name
  (`__r2`, ...). Profile files are never overwritten or deleted. Entries of OTHER campaigns and 1.0 entries are
  never superseded: they follow the close/refuse rules above. Without a `campaign`, nothing is superseded.
- Every registry file is backed up to `registry_backups/` first; each change is appended to `registry_changes.log`.
- **Transaction** (T28/C01): planning and writing hold `<registry dir>/registry.lock` (any process or checkout; a
  lock left by a crash is named in the error and deleted by hand). The profile name is reserved by an exclusive create.
  Each registry file is changed by ONE atomic replace; when the closed entry is in the 1.0 file, it is closed after
  the new 2.1 entry is written, so an interruption leaves an overlap (selection refuses it) that installing the same
  candidate again finishes, never a gap.
`dry_run=true` returns the plan and writes nothing (not even `out_path`). Returns the install record
(`action` = "installed" | "already_installed" | "dry_run"), also written to `out_path` when given.
"""
function install_profile_v2_1(candidate_path::AbstractString; rig_id::AbstractString, setting_id::AbstractString,
        camera_key, setting_match::AbstractDict, valid_from, status::AbstractString, reasons=String[], note::AbstractString="",
        campaign=nothing, acceptance_path=nothing, registry=nothing, dry_run::Bool=false, out_path=nothing)
    status in ("fitted", "provisional") || throw(ArgumentError("status must be fitted or provisional"))
    occursin(r"^[A-Za-z0-9_.-]+$", rig_id) || throw(ArgumentError("rig_id \"$rig_id\" has characters other than letters, digits, _ . -"))
    occursin(r"^[a-z0-9_]+$", setting_id) || throw(ArgumentError("setting_id \"$setting_id\" must be lower-case letters, digits and _"))
    status == "provisional" && isempty(reasons) && throw(ArgumentError("a provisional install needs its reasons"))
    isfile(candidate_path) || error("The fitted profile $candidate_path does not exist: the fit did not finish.")
    from = _v2_registry_date(valid_from)
    loc = registry_location_v2_1(registry)
    loc.v2_1_path === nothing && error("The registry $(loc.v1_path) is an old (1.0) registry file; new profiles go into a 2.1 registry. " *
        "Point CLICKER_REGISTRY_V2 at the registry directory instead.")
    candidate = _inst_validate_profile(candidate_path)
    source_sha = sha256_file(candidate_path)
    # planning and commit hold the registry lock (C01): no other install can read or write in between
    return _inst_with_registry_lock(loc.dir; active=!dry_run) do
    entries = registry_entries_v2_1(registry)
    campaign = campaign === nothing ? nothing : string(campaign)
    accept_sha = acceptance_path === nothing ? nothing : sha256_file(acceptance_path)
    same_key = [x for x in entries if registry_entry_active_v2_1(x) && x.lifted["rig_id"] == rig_id && x.lifted["setting_id"] == setting_id &&
        _inst_same_camera(x.lifted["camera_key"], camera_key)]
    for x in same_key
        # a no-op only for the same candidate with the same verdict: a new acceptance result is a new install
        x.origin == :v2_1 && get(x.entry, "source_sha256", nothing) == source_sha && _inst_from(x.lifted) == from &&
            get(x.entry, "acceptance_sha256", nothing) == accept_sha && x.entry["status"] == status &&
            String.(x.entry["reasons"]) == String.(collect(reasons)) || continue
        # an install interrupted after its new 2.1 entry but before closing a 1.0 entry left two open-ended entries
        # (selection refuses both as ambiguous): installing again finishes that close
        pending = [y for y in same_key if y !== x && y.lifted["valid_until"] === nothing && _inst_from(y.lifted) < from]
        length(pending) > 1 && error("The registry lists $(length(pending)) open-ended profiles for rig $rig_id, setting $setting_id " *
            "before $(x.entry["file"]); it must be fixed by hand.")
        closed = nothing
        if !isempty(pending) && !dry_run
            closed, _ = _inst_close_entry!(loc, only(pending), from - Day(1), string(Dates.now(Dates.UTC)) * "Z",
                "finishing the interrupted install of $(x.entry["file"]) for $rig_id/$setting_id from $from")
        end
        rec = Dict{String,Any}("action" => "already_installed", "status" => x.entry["status"], "entry" => x.entry,
            "profile_path" => x.path, "registry_path" => loc.v2_1_path, "closed_entry" => closed, "superseded_entries" => String[],
            "candidate" => Dict("path" => abspath(candidate_path), "sha256" => source_sha),
            "acceptance" => acceptance_path === nothing ? nothing : Dict("path" => abspath(acceptance_path), "sha256" => accept_sha),
            "message" => closed === nothing ? "This calibration is already installed as $(x.entry["file"]); nothing was changed." :
                "This calibration was already installed as $(x.entry["file"]); the interrupted end of that install was finished " *
                "($(closed["file"]) now ends on $(closed["valid_until_after"])).")
        out_path === nothing || dry_run || write_json(out_path, rec)
        return rec
    end
    # what has to change, refused before any write
    to_supersede = campaign === nothing ? NamedTuple[] :
        [x for x in same_key if x.origin == :v2_1 && get(x.entry, "campaign", nothing) == campaign]
    others = [x for x in same_key if !(x in to_supersede)]
    to_close = [x for x in others if x.lifted["valid_until"] === nothing && _inst_from(x.lifted) < from]
    length(to_close) > 1 && error("The registry already lists $(length(to_close)) open-ended profiles for rig $rig_id, setting $setting_id " *
        "($(join([x.lifted["file"] for x in to_close], ", "))); it must be fixed by hand before installing.")
    conflicts = [x for x in others if !(x in to_close) && _inst_until(x.lifted) >= from]
    isempty(conflicts) || error("Not installed: rig $rig_id, setting $setting_id already has a profile valid on or after $from " *
        "($(join(["$(x.lifted["file"]) $(_v2_registry_window(x.lifted))" for x in conflicts], "; "))). Existing profiles are never " *
        "replaced, and only a profile of the same campaign can be superseded$(campaign === nothing ? " (this install names no campaign)" : ""). " *
        "Give this calibration a later start date (valid_from), or ask the person who manages the calibrations to retire the old entry.")
    base = "$(rig_id)__$(setting_id)__$(Dates.format(from, "yyyymmdd"))"
    name = base * ".json"; k = 1
    # a name is taken if a file has it here or in archive/ (retired profiles), or an entry lists it in any folder
    taken(n) = ispath(joinpath(loc.dir, n)) || ispath(joinpath(loc.dir, "archive", n)) ||
               any(x -> basename(x.lifted["file"]) == n, entries)
    while taken(name)
        k += 1; name = "$(base)__r$(k).json"
    end
    profile_path = joinpath(dirname(loc.v2_1_path), name)
    installed = Dict{String,Any}(candidate)
    installed["valid_from"] = string(from); installed["valid_until"] = nothing
    accept = acceptance_path === nothing ? nothing : Dict("path" => abspath(acceptance_path), "sha256" => accept_sha)
    superseded_files = [x.lifted["file"] for x in to_supersede]
    stamp = string(Dates.now(Dates.UTC)) * "Z"
    installed["install"] = Dict{String,Any}("status" => status, "reasons" => collect(reasons), "rig_id" => rig_id,
        "setting_id" => setting_id, "source" => Dict("path" => abspath(candidate_path), "sha256" => source_sha),
        "acceptance" => accept, "campaign" => campaign, "supersedes" => superseded_files, "installed_utc" => stamp)
    entry = Dict{String,Any}("rig_id" => rig_id, "setting_id" => setting_id, "camera_key" => camera_key === nothing ? nothing : string(camera_key),
        "setting_match" => setting_match, "valid_from" => string(from), "valid_until" => nothing, "file" => name, "sha256" => "",
        "status" => status, "reasons" => collect(reasons), "note" => note, "source" => abspath(candidate_path),
        "source_sha256" => source_sha, "acceptance_sha256" => accept === nothing ? nothing : accept["sha256"], "installed" => stamp,
        "campaign" => campaign, "supersedes" => superseded_files)
    close_rec = isempty(to_close) ? nothing : (x = only(to_close);
        Dict{String,Any}("file" => x.lifted["file"], "registry" => x.origin == :v1 ? loc.v1_path : loc.v2_1_path,
            "index" => x.index, "valid_until_before" => nothing, "valid_until_after" => string(from - Day(1))))
    # uniqueness after the change (in memory)
    after = [x.lifted for x in entries if registry_entry_active_v2_1(x) && !(x in to_close) && !(x in to_supersede)]
    isempty(to_close) || push!(after, merge(only(to_close).lifted, Dict{String,Any}("valid_until" => string(from - Day(1)))))
    push!(after, entry)
    bad = registry_overlaps_v2_1(after)
    isempty(bad) || error("Not installed: profile selection would not be unique for $(join(["$a / $b" for (a, b) in bad], ", ")).")
    plan = Dict{String,Any}("action" => dry_run ? "dry_run" : "installed", "status" => status, "reasons" => collect(reasons),
        "profile_path" => profile_path, "registry_path" => loc.v2_1_path, "closed_entry" => close_rec, "entry" => entry,
        "superseded_entries" => superseded_files,
        "candidate" => Dict("path" => abspath(candidate_path), "sha256" => source_sha), "acceptance" => accept)
    dry_run && return plan
    # 1. the new profile file: the name is reserved by an exclusive create, so a file that appeared meanwhile (an
    # unlisted file, another tool) is never replaced; the content then replaces only that empty reservation
    while !_inst_exclusive_create(profile_path)
        k += 1; name = "$(base)__r$(k).json"
        while taken(name); k += 1; name = "$(base)__r$(k).json"; end
        profile_path = joinpath(dirname(loc.v2_1_path), name)
    end
    entry["file"] = name; plan["profile_path"] = profile_path
    try
        _inst_replace_json(profile_path, installed)
        _inst_validate_profile(profile_path)
    catch
        rm(profile_path; force=true)   # only the file this call reserved
        rethrow()
    end
    entry["sha256"] = sha256_file(profile_path)
    backups = String[]
    reg = loc.v2_1_path
    try
        # 2. ONE atomic replace of the 2.1 registry: the new entry, this campaign's superseded entries and (when it is
        # in this file) the closed previous entry
        raw = isfile(reg) ? _inst_read_v2_1(reg) : Dict{String,Any}("schema_version" => _INST_REGISTRY_V2_1_SCHEMA, "profiles" => Any[])
        close_here = close_rec !== nothing && only(to_close).origin == :v2_1
        if close_here
            e = raw["profiles"][close_rec["index"]]
            e["file"] == close_rec["file"] && e["valid_until"] === nothing || error("Registry $reg changed while installing; nothing was closed.")
            e["valid_until"] = close_rec["valid_until_after"]
        end
        for x in to_supersede   # the same campaign's earlier entries: status only, the files stay
            e = raw["profiles"][x.index]
            e["file"] == x.lifted["file"] && e["status"] != "superseded" || error("Registry $reg changed while installing; nothing was superseded.")
            e["status"] = "superseded"; e["superseded_by"] = name; e["superseded_utc"] = stamp
        end
        push!(raw["profiles"], entry)
        b21 = _inst_backup(reg, dirname(reg))
        b21 === nothing || push!(backups, b21)
        _inst_replace_json(reg, raw)
        close_here && _inst_log(dirname(reg), Dict("time_utc" => stamp, "action" => "close_valid_until", "registry" => reg,
            "file" => close_rec["file"], "valid_until" => close_rec["valid_until_after"],
            "reason" => "new profile $name for $rig_id/$setting_id from $from", "backup" => b21))
        _inst_log(dirname(reg), Dict("time_utc" => stamp, "action" => "install", "registry" => reg, "file" => name, "sha256" => entry["sha256"],
            "status" => status, "reasons" => collect(reasons), "source" => abspath(candidate_path), "source_sha256" => source_sha,
            "campaign" => campaign, "supersedes" => superseded_files, "backup" => b21))
        for f in superseded_files
            _inst_log(dirname(reg), Dict("time_utc" => stamp, "action" => "supersede", "registry" => reg, "file" => f,
                "superseded_by" => name, "campaign" => campaign, "backup" => b21))
        end
        # 3. a previous entry in the 1.0 registry (another file) is closed AFTER the new entry exists: an interruption in
        # between leaves an overlap that selection refuses as ambiguous and that installing again finishes, never a gap
        if close_rec !== nothing && !close_here
            _, b1 = _inst_close_entry!(loc, only(to_close), from - Day(1), stamp, "new profile $name for $rig_id/$setting_id from $from")
            b1 === nothing || push!(backups, b1)
        end
    catch err
        error("Install of $name failed after the profile file was written ($(sprint(showerror, err))). The registry backups are " *
            "$(isempty(backups) ? "none" : join(backups, ", ")). Run the install again: it finishes an interrupted install or refuses with a reason.")
    end
    plan["entry"] = entry; plan["backups"] = backups
    plan["message"] = (status == "fitted" ? "Installed $name as a fitted calibration." :
        "Installed $name as a PROVISIONAL calibration: " * join(reasons, " ")) *
        (isempty(superseded_files) ? "" : " It replaces $(join(superseded_files, ", ")) from the same campaign, which is kept but no longer used.")
    out_path === nothing || write_json(out_path, plan)
    return plan
    end   # registry lock
end
