# Run only the test files whose code changed since they last passed.
#
#   julia scripts/test_impacted.jl            run the impacted tests
#   julia scripts/test_impacted.jl --list     show them, with the changed names, run nothing
#   julia scripts/test_impacted.jl --all      run every test file
#   julia scripts/test_impacted.jl --watch [--notify t42]
#                                             wait for edits, run, and send failures with `hc send`
#   julia scripts/test_impacted.jl --accept   record the current code as passing (after a full green run)
#
# Each test file reaches the functions and types it names, then those that they name, and
# so on. Its fingerprint covers these definitions, the data files they quote and the
# manifest; comments and docstrings do not count. Names are matched without types, so the
# selection errs on the large side. Calls built from strings escape it: keep an occasional
# full run, always before a merge.
using SHA, TOML

const ROOT = dirname(@__DIR__)
const STATE = joinpath(ROOT, "tmp", "test_state.toml")
sha(x) = bytes2hex(sha1(x))[1:16]

clean(x) = x
function clean(e::Expr)
    # Drop docstrings and line numbers.
    e.head === :macrocall && e.args[1] isa GlobalRef && e.args[1].name === Symbol("@doc") && return clean(e.args[end])
    Expr(e.head, (clean(a) for a in e.args if !(a isa LineNumberNode))...)
end
# Printing an expression without its line numbers fails in Base: write the tree instead.
text(x) = repr(x)
text(e::Expr) = string("(", e.head, " ", join(map(text, e.args), " "), ")")
parse_file(path) = clean(Meta.parseall(read(path, String); filename=path))

mentions!(names, strings, x) = nothing
mentions!(names, strings, x::Symbol) = push!(names, x)
mentions!(names, strings, x::QuoteNode) = mentions!(names, strings, x.value)
mentions!(names, strings, x::String) = push!(strings, x)
mentions!(names, strings, x::Expr) = foreach(a -> mentions!(names, strings, a), x.args)
function mentions(x)
    names, strings = Set{Symbol}(), Set{String}()
    mentions!(names, strings, x)
    names, strings
end

mentions_in_order(x) = Any[x]
mentions_in_order(e::Expr) = reduce(vcat, map(mentions_in_order, e.args); init=Any[])

"""Name a definition gives, `nothing` if it extends another module, `missing` if unknown."""
def_name(x) = missing
def_name(x::Symbol) = x
function def_name(e::Expr)
    h = e.head
    h in (:function, :macro, :(=), :const, :where, :curly, :(<:), :call, :abstract, :primitive, :global) || h === :struct ||
        return h === :(::) ? def_name(e.args[end]) : h === :. ? nothing : missing
    h === :struct && return def_name(e.args[2])
    n = def_name(e.args[1])
    h === :macro && n isa Symbol ? Symbol("@", n) : n
end

struct Node
    text::String
    names::Set{Symbol}
    strings::Set{String}
end
Node(e) = Node(text(e), mentions(e)...)

"""Definitions of `src/`, by name; methods added to other modules; everything else."""
function definitions()
    defs, extensions, loose = Dict{Symbol,Vector{Node}}(), Tuple{Any,Node}[], Node[]
    folder = Ref("")
    function load(path)
        old, folder[] = folder[], dirname(path)
        add(parse_file(path))
        folder[] = old
    end
    add(e) = nothing
    function add(e::Expr)
        h = e.head
        h in (:using, :import) && return push!(loose, Node(e))
        # An export counts as part of the exported name.
        h in (:export, :public) && return foreach(n -> push!(get!(defs, n, Node[]), Node(Expr(h, n))), e.args)
        h === :module && return add(e.args[3])
        h in (:toplevel, :block) && return foreach(add, e.args)
        # Follow the real includes: a file that is no longer loaded no longer counts.
        h === :call && e.args[1] === :include && return load(joinpath(folder[], filter(x -> x isa String, mentions_in_order(e))...))
        if h === :macrocall
            inner = e.args[end]
            if inner isa Expr && !ismissing(def_name(inner))
                return record(def_name(inner), inner, e)
            end
            return push!(loose, Node(e))
        end
        if h in (:(=), :const, :global)
            lhs = h === :(=) ? e.args[1] : e.args[1] isa Expr ? e.args[1].args[1] : e.args[1]
            if lhs isa Expr && lhs.head === :tuple
                return foreach(n -> n isa Symbol && push!(get!(defs, n, Node[]), Node(e)), lhs.args)
            end
        end
        record(def_name(e), e, e)
    end
    function record(name, inner, e)
        name isa Symbol && return push!(get!(defs, name, Node[]), Node(e))
        name === nothing ? push!(extensions, (first(mentions(inner.args[1])), Node(e))) : push!(loose, Node(e))
    end
    load(joinpath(ROOT, "src", "GaSdf.jl"))
    # A method added to Base matters to whoever uses one of the package names in its signature.
    for (names, node) in extensions
        own = filter(n -> haskey(defs, n), names)
        isempty(own) ? push!(loose, node) : foreach(n -> push!(defs[n], node), own)
    end
    defs, loose
end

"""Tracked and new files outside `src/`, by file name, to resolve quoted paths."""
function quoted_files()
    paths = readlines(`git -C $ROOT ls-files --cached --others --exclude-standard`)
    d = Dict{String,Vector{String}}()
    for p in paths
        isfile(joinpath(ROOT, p)) && !(startswith(p, "src/") && endswith(p, ".jl")) && push!(get!(d, basename(p), String[]), p)
    end
    d
end

"""Parts reached by each test file: name => hash."""
function fingerprints()
    defs, loose = definitions()
    files = quoted_files()
    common = Dict{String,String}("(top level)" => sha(join(sort!([n.text for n in loose]))))
    for f in ("Project.toml", "Manifest.toml", "test/Project.toml")
        isfile(joinpath(ROOT, f)) && (common[f] = sha(read(joinpath(ROOT, f))))
    end
    loose_names = union(Set{Symbol}(), (n.names for n in loose)...)
    hashes = Dict(k => sha(join(sort!([n.text for n in v]))) for (k, v) in defs)
    out = Dict{String,Dict{String,String}}()
    # The runner itself counts, apart from its list of files. Files it does not list never run.
    runner = parse_file(joinpath(ROOT, "test", "runtests.jl"))
    listed = only(e for e in runner.args if e isa Expr && e.head === :const && e.args[1].args[1] === :FILES)
    common["test/runtests.jl"] = sha(text(Expr(:block, filter(!=(listed), runner.args)...)))
    for t in ["test_$f.jl" for f in listed.args[1].args[2].args]
        parts = copy(common)
        seen = Set{Symbol}()
        queue = collect(loose_names)
        function visit(names, strings)
            append!(queue, names)
            for s in strings, p in get(files, basename(s), String[])
                haskey(parts, p) && continue
                parts[p] = sha(read(joinpath(ROOT, p)))
                endswith(p, ".jl") && visit(mentions(parse_file(joinpath(ROOT, p)))...)
            end
        end
        tree = parse_file(joinpath(ROOT, "test", t))
        parts["test/$t"] = sha(text(tree))
        visit(mentions(tree)...)
        while !isempty(queue)
            n = pop!(queue)
            (n in seen || !haskey(defs, n)) && continue
            push!(seen, n)
            parts[string(n)] = hashes[n]
            foreach(d -> visit(d.names, d.strings), defs[n])
        end
        out[t[6:end-3]] = parts
    end
    out
end

load_state() = isfile(STATE) ? TOML.parsefile(STATE) : Dict{String,Any}()
function save_state(state)
    mkpath(dirname(STATE))
    open(io -> TOML.print(io, state; sorted=true), STATE, "w")
end

changes(now, old) = sort!([k for k in union(keys(now), keys(old)) if get(now, k, "") != get(old, k, "")])

function impacted(now, state)
    [(; test=t, why=haskey(state, t) ? changes(now[t], state[t]) : ["never passed"])
     for t in sort!(collect(keys(now))) if get(state, t, nothing) != now[t]]
end

"""Run the given test files; returns those that failed."""
function run_tests(tests, now)
    results = tempname()
    code = "using Pkg; Pkg.test(test_args=$(repr(["=" .* tests;])))"
    cmd = addenv(`nice julia -t 4 --project=$ROOT -e $code`, "GASDF_TEST_RESULTS" => results)
    ok = success(pipeline(ignorestatus(cmd); stdout, stderr))
    passed = isfile(results) ? readlines(results) : String[]
    # A run that ends in an error proves nothing, even if every file wrote its name.
    ok || length(passed) < length(tests) || (println("The run failed after its last file: nothing recorded."); empty!(passed))
    # Code edited during the run may not be the code that passed.
    after = fingerprints()
    state = load_state()
    foreach(t -> state[t] = now[t], filter(t -> t in tests && get(after, t, nothing) == now[t], passed))
    foreach(t -> delete!(state, t), setdiff(tests, passed))
    save_state(state)
    setdiff(tests, passed)
end

function show_list(list, total)
    println(length(list), " impacted test files out of ", total)
    for (; test, why) in list
        println("  ", rpad(test, 26), join(first(why, 6), ", "), length(why) > 6 ? ", … ($(length(why)))" : "")
    end
end

function watch(notify)
    println("Watching ", ROOT)
    tried = Dict{String,Any}()
    last_seen = nothing
    while true
        now = try
            fingerprints()
        catch err
            err isa InterruptException && rethrow()
            println("Unreadable code, waiting: ", first(sprint(showerror, err), 200))
            sleep(15)
            continue
        end
        # Wait until the code stops moving, and do not repeat a failure on the same code.
        list = filter(q -> get(tried, q.test, nothing) != now[q.test], impacted(now, load_state()))
        if !isempty(list) && now == last_seen
            show_list(list, length(now))
            tests = [q.test for q in list]
            foreach(t -> tried[t] = now[t], tests)
            failed = run_tests(tests, now)
            println(isempty(failed) ? "OK: all impacted tests pass." : "FAILED: " * join(failed, ", "))
            isempty(failed) || isnothing(notify) || run(ignorestatus(`hc send $notify "[tests] Échec dans $ROOT : $(join(failed, ", ")). Sortie complète : hc read $(get(ENV, "HC_TERMINAL_ID", "?"))"`))
        end
        last_seen = now
        sleep(20)
    end
end

function main(args)
    i = findfirst(==("--notify"), args)
    "--watch" in args && return watch(isnothing(i) ? nothing : args[i+1])
    now = fingerprints()
    if "--accept" in args
        save_state(now)
        return println("Recorded ", length(now), " test files as passing.")
    end
    list = "--all" in args ? [(; test=t, why=["--all"]) for t in sort!(collect(keys(now)))] : impacted(now, load_state())
    show_list(list, length(now))
    "--list" in args || isempty(list) || exit(isempty(run_tests([q.test for q in list], now)) ? 0 : 1)
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
