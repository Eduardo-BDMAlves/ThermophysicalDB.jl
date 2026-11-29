# The text that stands for a reference in a figure: "Mylona et al. (2020)" and the other styles
# that `label_style` says.

const LABEL_STYLES = (:author_year, :author_year_paren, :surname_year, :numeric, :key, :doi)

# What each way of labelling a reference is, for the messages.
const LABEL_STYLE_HELP = (
    author_year = "Mylona et al. (2020)",
    author_year_paren = "(Mylona et al., 2020)",
    surname_year = "Mylona 2020",
    numeric = "[1]",
    key = "mylona2020surfaces",
    doi = "the DOI",
)

function check_label_style(style)
    (style isa Function || style in LABEL_STYLES) || throw(
        ArgumentError(
            "label_style must be one of $(LABEL_STYLES) or a function of the reference, got $(repr(style))",
        ),
    )
    return style
end

# The authors, title and journal of the references of a selection, by the key of the table.
function reference_infos(view::DataView, out::Dict{RefKey,RefInfo} = Dict{RefKey,RefInfo}())
    ds = view.dataset
    m, ex, rf = ds.measurements, ds.experiments, ds.references
    seen = Set{Int}()
    last_experiment = 0
    for r in view.rows
        e = Int(m.experiment[r])
        e == last_experiment && continue
        last_experiment = e
        ref = Int(ex.reference[e])
        ref in seen && continue
        push!(seen, ref)
        key = (pool_string(ds.sources, rf.source[ref]), rf.doi[ref], rf.year[ref])
        haskey(out, key) ||
            (out[key] = RefInfo(rf.authors[ref], rf.title[ref], rf.journal[ref]))
    end
    return out
end

function reference_infos(view::DatabaseView)
    out = Dict{RefKey,RefInfo}()
    for part in view.parts
        reference_infos(part, out)
    end
    return out
end

reference_infos(::Any) = Dict{RefKey,RefInfo}()

# The surname of an author written "Family, Given" or "Given Family".
function author_surname(author::AbstractString)
    text = strip(author)
    isempty(text) && return ""
    occursin(',', text) && return String(strip(first(split(text, ','))))
    return String(last(split(text)))
end

# The authors of a label: "Mylona", "Mylona and Silva", "Mylona et al."
function author_text(names::Vector{String})
    length(names) == 1 && return names[1]
    length(names) == 2 && return string(names[1], " and ", names[2])
    return string(names[1], " et al.")
end

# The label of a reference with the surnames `names` (empty: they are not known) and the text of
# its year (`2020`, `2020a`, `n.d.`); `doi` stands in when there are no authors.
function format_reference(style::Symbol, names::Vector{String}, year::AbstractString, doi)
    if isempty(names)
        return isempty(doi) ? String(year) : String(doi)
    elseif style === :author_year
        return string(author_text(names), " (", year, ")")
    elseif style === :author_year_paren
        return string("(", author_text(names), ", ", year, ")")
    elseif style === :surname_year
        return string(names[1], " ", year)
    end
    return String(doi)
end

# The numbers 1, 2, ... in the order in which the references first appear.
function numeric_labels(keys_::Vector{RefKey})
    return Dict{RefKey,String}(k => string("[", i, "]") for (i, k) in enumerate(keys_))
end

# The keys of the style of the reference manager (`mylona2020surfaces`) of the references.
function key_labels(keys_::Vector{RefKey}, infos::Dict{RefKey,RefInfo})
    entries = BibEntry[]
    for k in keys_
        info = get(infos, k, nothing)
        fields = Pair{String,String}[]
        k[2] == "" || push!(fields, "doi" => k[2])
        k[3] > 0 && push!(fields, "year" => string(k[3]))
        if info !== nothing
            isempty(info.authors) || push!(fields, "author" => join(info.authors, " and "))
            isempty(info.title) || push!(fields, "title" => info.title)
        end
        push!(entries, BibEntry("misc", "", fields))
    end
    assign_keys!(entries)
    return Dict{RefKey,String}(k => e.key for (k, e) in zip(keys_, entries))
end

# The label of each reference (by key) in the style, with the letters a, b, ... after the year
# when two references have the same label (the same authors and year), in the order of their DOI.
function label_table(
    keys_::Vector{RefKey},
    infos::Dict{RefKey,RefInfo},
    style::Union{Symbol,Function},
)
    if style isa Function
        return Dict{RefKey,String}(
            k => String(
                style((;
                    source = k[1],
                    doi = k[2],
                    year = Int(k[3]),
                    authors = get(infos, k, RefInfo(String[], "", "")).authors,
                    title = get(infos, k, RefInfo(String[], "", "")).title,
                    journal = get(infos, k, RefInfo(String[], "", "")).journal,
                )),
            ) for k in keys_
        )
    end
    style === :numeric && return numeric_labels(keys_)
    style === :key && return key_labels(keys_, infos)
    surnames(k) = [
        s for s in author_surname.(get(infos, k, RefInfo(String[], "", "")).authors) if
        !isempty(s)
    ]
    year_text(k, suffix = "") = k[3] > 0 ? string(k[3], suffix) : string("n.d.", suffix)
    plain = Dict{RefKey,String}(
        k => format_reference(style, surnames(k), year_text(k), k[2]) for k in keys_
    )
    groups = Dict{String,Vector{RefKey}}()
    for k in keys_
        push!(get!(Vector{RefKey}, groups, plain[k]), k)
    end
    out = copy(plain)
    for (_, members) in groups
        length(members) > 1 || continue
        sort!(members; by = k -> (k[2], k[1]))
        for (rank, k) in enumerate(members)
            out[k] = format_reference(
                style,
                surnames(k),
                year_text(k, letter_suffix(rank)),
                k[2],
            )
        end
    end
    return out
end

"""
    reference_label_texts(data, style = work_defaults().label_style) -> Vector{String}

The label of the reference of each point, as the legends of the figures write it. `style` is
`:author_year` (`Mylona et al. (2020)`), `:author_year_paren` (`(Mylona et al., 2020)`),
`:surname_year` (`Mylona 2020`), `:numeric` (`[1]`, in the order of the points), `:key` (the key
of the reference manager, `mylona2020surfaces`), `:doi` (the DOI) or a function of the
reference, which gets `(; source, doi, year, authors, title, journal)` and returns the text.

One author gives `Mylona`, two give `Mylona and Silva` and three or more give `Mylona et al.`. When
two references of the selection have the same label, letters follow the year (`2020a`, `2020b`)
in the order of their DOI, so the letters depend on the selection. Without authors (data that
are not from a database) or without a year the label falls back to the DOI, or to the year.
A function must give a different text to each reference: the points of two references with
the same text are one group of the legend.
"""
function reference_label_texts(d::PlotData, style::Union{Symbol,Function} = :default)
    style = check_label_style(resolve_label_style(style))
    style === :doi && return reference_labels(d)
    source = column(d, :source)
    doi = column(d, :doi)
    year = column(d, :year)
    keys_ = RefKey[]
    seen = Set{RefKey}()
    ids = Vector{RefKey}(undef, length(d))
    for i = 1:length(d)
        k = (source[i], doi[i], year[i])
        ids[i] = k
        k in seen || (push!(seen, k); push!(keys_, k))
    end
    table_ = label_table(keys_, d.refs, style)
    return String[table_[k] for k in ids]
end
