# Shared sampling and coordinate controls for the Riley viewers.
using Kleinian, Riley

const RILEY_COORDINATES = [("Original z", :original), ("Compactified 1/(z+i)", :compact)]
const RILEY_DEPTHS = [("Automatic", :auto); [(string(d), d) for d in 0:16]]

function riley_stream(ρ; budget, depth=:auto)
    budget isa Integer && budget > 0 || throw(ArgumentError("point budget must be positive"))
    depth === :auto || (depth isa Integer && depth >= 0) ||
        throw(ArgumentError("depth must be nonnegative or :auto"))
    generators = rileygroup(ComplexF64(ρ))
    automatic = limitsetstream(generators; depth=:auto, maxpoints=budget)
    chosen = depth === :auto ? automatic.depth : min(depth, automatic.depth)
    limitsetstream(generators; depth=chosen, maxpoints=budget)
end

function riley_chart(coordinates)
    coordinates === :original && return identity
    coordinates === :compact && return MobiusIsometry(conj.([0.0 1.0; 1.0 im]))
    throw(ArgumentError("unknown boundary coordinates: $coordinates"))
end

function riley_boundary_view!(axis, coordinates)
    if coordinates === :original
        axis.title[] = "Boundary orbit · z"
        limits!(axis, -3, 3, -3, 3)
    else
        axis.title[] = "Boundary orbit · w = 1/(z+i)"
        limits!(axis, -1.1, 1.1, -2.1, .1)
    end
end

function riley_control_index(options, value)
    index = findfirst(option -> last(option) == value, options)
    isnothing(index) && throw(ArgumentError("unsupported control value: $value"))
    index
end

# Shared throttled drag/preview interaction. Release always requests refinement.
function riley_parameter_drag!(fig, pax, parameter, refresh)
    dragging = Ref(false)
    lastupdate = Ref(0.0)
    function mouseupdate(preview)
        q = mouseposition(pax)
        refresh(complex(max(0.0,q[1]),max(0.0,q[2]));preview)
    end
    on(events(fig).mousebutton;priority=100) do event
        if event.button == Mouse.left
            if event.action == Mouse.press && is_mouseinside(pax.scene)
                dragging[] = true
                lastupdate[] = time()
                mouseupdate(true)
                return Consume(true)
            elseif event.action == Mouse.release && dragging[]
                dragging[] = false
                is_mouseinside(pax.scene) ? mouseupdate(false) : refresh(parameter[])
                return Consume(true)
            end
        end
        Consume(false)
    end
    on(events(fig).mouseposition;priority=100) do _
        if dragging[]
            if is_mouseinside(pax.scene) && time()-lastupdate[] >= .125
                mouseupdate(true)
                lastupdate[] = time()
            end
            return Consume(true)
        end
        Consume(false)
    end
    nothing
end
