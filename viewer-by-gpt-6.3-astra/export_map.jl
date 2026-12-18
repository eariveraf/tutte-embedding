using Base64

# Write standalone HTML and an embeddable script from the same sampled walk.
# The binary arrays use zero-based indices in JS.
function export_map(path, bdry, bulk, edges, adj, center;
                    output=get(ENV,"TUTTE_HTML",joinpath(dirname(@__DIR__),"tutte.html")),
                    js_output=joinpath(dirname(output),"tutte-viewer.js"))
    abspath(output) == abspath(js_output) && error("The two output paths must differ.")
    b = length(bdry)
    coords = [bdry; bulk]
    @assert length(coords) < typemax(UInt32)
    # Sample the same stopped walk as the GLMakie animation.
    walk = UInt32[center-1]
    v = center
    while v > b
        v = rand(adj[v])
        push!(walk, v-1)
    end
    # The k-th east step creates vertex b+k. Keep the other steps too.
    function emit(io, items, T)
        enc = Base64EncodePipe(io)
        for x in items
            write(enc, htol(T(x)))
        end
        close(enc)
    end
    template = read(joinpath(@__DIR__,"tutte-template.html"),String)
    head,tail = split(template,"/*MAP_DATA*/"; limit=2)
    # Encode the large arrays once for both files.
    data = sprint() do io
        print(io,"const B=",b,", raw=['")
        emit(io,(reinterpret(UInt64,t) for z in coords for t in (real(z),imag(z))),UInt64)
        print(io,"','")
        emit(io,(v-1 for pair in edges for v in pair),UInt32)
        print(io,"','")
        emit(io,walk,UInt32)
        print(io,"','")
        for i in 2:length(path)
            dx,dy=path[i].-path[i-1]
            print(io,dx==1 ? 'R' : dx==-1 ? 'L' : dy==1 ? 'U' : 'D')
        end
        print(io,"'];")
    end
    open(output,"w") do io
        print(io,head,data,tail)
    end

    # Keep the large arrays out of the iframe's srcdoc attribute.
    embedded = head * "const {B,raw}=parent.tutteData;" * tail
    open(js_output,"w") do io
        println(io,"(()=>{")
        println(io,data)
        println(io,"window.tutteData={B,raw};")
        print(io,"document.getElementById('tutte-viewer').srcdoc=", '"')
        escape_string(io,embedded,('"',))
        println(io,'"',";})();")
    end
    println("Wrote ",output," and ",js_output," with ",length(coords)," vertices, ",length(path)-1,
            " encoding steps and ",length(walk)-1," random walk steps.")
end
