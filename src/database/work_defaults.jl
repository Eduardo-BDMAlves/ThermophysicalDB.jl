# The settings of the session that every table, export and figure shares: which publication is
# "this work", how the exports cite it and how a reference is written. One place, so that the
# tables of the references and the legends of the figures of an article agree.

const WORK_DEFAULT_VALUES = (this_work = :auto, cite = :auto, label_style = :author_year)

# The settings that were changed in this session (empty after a load of the package and after
# `database()` or `reset_work_defaults!()`).
const WORK_DEFAULTS = Dict{Symbol,Any}()

# The pairs (name, value) whose use was already announced in this session.
const WORK_DEFAULTS_ANNOUNCED = Set{Tuple{Symbol,Any}}()

work_default(name::Symbol) = get(WORK_DEFAULTS, name, getfield(WORK_DEFAULT_VALUES, name))

function check_work_default(name::Symbol, value)
    ok = if name === :this_work
        value isa Bool || value === :auto || value isa AbstractString || value isa Publication
    elseif name === :cite
        value in CITE_CHOICES
    elseif name === :label_style
        value in LABEL_STYLES || value isa Function
    else
        false
    end
    ok || throw(
        ArgumentError(
            "invalid value $(repr(value)) for the setting $(repr(name)): `this_work` is `:auto`, " *
            "`true`, `false`, the name of a publication or a `Publication`; `cite` is one of " *
            "$(CITE_CHOICES); `label_style` is one of $(LABEL_STYLES) or a function",
        ),
    )
    return value isa AbstractString ? String(value) : value
end

"""
    work_defaults(; this_work, cite, label_style) -> NamedTuple

The settings that tables, exports and figures use when a call does not give them, for this Julia
session. Without arguments it returns the current ones. Set them once, at the start of the work,
and every call follows them: the references table, the exported points, the BibTeX file and the
legends of the figures write the same text for the same article.

- `this_work`: which data are "This work" (`:auto`, `true`, `false`, the name of a publication or a
  [`Publication`](@ref); see [`add_publication!`](@ref)). `:auto`, the starting value, is the only
  publication of the database.
- `cite`: how the exports refer to the data of the user (`:auto`, the one of the publication,
  `:label`, `:unpublished` or `:published`; see [`Publication`](@ref)).
- `label_style`: how a reference is written (`:author_year`, `:author_year_paren`,
  `:surname_year`, `:numeric`, `:key`, `:doi` or a function; see [`reference_label_texts`](@ref)).

An argument of a call always wins over these settings, and a setting wins over what the database
stores (the `cite` of its publication, for example). They are not kept for the next session, and
they return to the starting values when the package is loaded, when [`database`](@ref) is called
and with [`reset_work_defaults!`](@ref). The first time a setting that is not the starting one
decides something, a message says so.

# Examples

```julia
work_defaults(this_work = "ethanol-article", label_style = :author_year)
table(points(db; component = "ethanol"))      # "This work" is the publication above
plot_xpt(points(db; component = "ethanol"))   # the same label in the legend
work_defaults()                               # what is in force
```
"""
function work_defaults(; kwargs...)
    for (k, v) in kwargs
        haskey(WORK_DEFAULT_VALUES, k) || throw(
            ArgumentError(
                "unknown setting $(repr(k)); they are $(keys(WORK_DEFAULT_VALUES))",
            ),
        )
        WORK_DEFAULTS[k] = check_work_default(k, v)
    end
    return NamedTuple{keys(WORK_DEFAULT_VALUES)}(
        map(work_default, keys(WORK_DEFAULT_VALUES)),
    )
end

"""
    reset_work_defaults!()

Return the settings of [`work_defaults`](@ref) to their starting values.
"""
function reset_work_defaults!()
    empty!(WORK_DEFAULTS)
    empty!(WORK_DEFAULTS_ANNOUNCED)
    return work_defaults()
end

# A setting of the session that is used because the call did not give it: said once.
function announce_work_default(name::Symbol, value)
    key = (name, value isa Function ? :function : value)
    key in WORK_DEFAULTS_ANNOUNCED && return nothing
    push!(WORK_DEFAULTS_ANNOUNCED, key)
    @info "$(name) = $(repr(value)) comes from `work_defaults()`; a call can give its own"
    return nothing
end

# What a call that does not give `this_work` (`:auto`) and `cite` (`:auto`) uses.
function session_this_work(this_work)
    this_work === :auto || return this_work
    value = work_default(:this_work)
    value === :auto || announce_work_default(:this_work, value)
    return value
end

function session_cite(cite::Symbol)
    cite === :auto || return cite
    value = work_default(:cite)
    value === :auto || announce_work_default(:cite, value)
    return value
end

# What a call that does not give `label_style` (`:default`) uses.
function resolve_label_style(style)
    style === :default || return style
    value = work_default(:label_style)
    value === :author_year || announce_work_default(:label_style, value)
    return value
end
