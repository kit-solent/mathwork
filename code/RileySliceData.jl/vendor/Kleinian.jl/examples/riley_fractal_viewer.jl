# Load GLMakie for interaction, or CairoMakie for static exports, first.
using Kleinian, Riley
isdefined(@__MODULE__, :riley_stream) || include("riley_sampling.jl")

"""
    riley_fractal_viewer(; samples=1_000_000, previewpoints=10_000,
                         depth=:auto, coordinates=:original, background=true)

Fractal-only Riley explorer using complete streamed reduced-word levels.
Point budgets and the maximum depth control jointly bound each redraw.
Automatic depth chooses the deepest complete level that fits the budget.
Coordinate choices are the original z-plane and w=1/(z+i). Click/drag the
parameter; release refines. Generation yields in batches so newer requests
can cancel obsolete work. Only compact Point2d coordinates are retained.
`background=false` makes updates synchronous for scripts/tests. For background
exports, `wait(view.task[])` before saving. Returns controls and
`set_parameter!(ρ; preview=false)` for scripted updates.
Optional `parameter_filter(ρ)` rejects selections before changing geometry;
`parameter_overlay!(axis)` draws a parameter-space overlay. `initialparameter`
must pass the filter. These hooks do not change the default unconstrained view.
"""
function riley_fractal_viewer(;samples::Integer=1_000_000,previewpoints::Integer=10_000,
                              depth=:auto,coordinates=:original,background=true,
                              initialparameter=2.0im,parameter_filter=(_ -> true),
                              parameter_overlay! = (_ -> nothing))
    1 <= samples <= 10_000_000 || throw(ArgumentError("samples must be between 1 and 10 million"))
    previewpoints > 0 || throw(ArgumentError("previewpoints must be positive"))
    parameter_filter(initialparameter) || throw(ArgumentError("initial parameter is rejected by the parameter filter"))
    budgets = sort!(unique!([100_000,250_000,500_000,1_000_000,2_000_000,5_000_000,10_000_000,Int(samples)]))
    fig = Figure(size=(1600,950),figure_padding=22)
    Label(fig[1,1:2],"Riley fractals · drag the parameter, release for detail",fontsize=25)
    pax = Axis(
        fig[2,1];
        title="Parameter ρ",
        xlabel="Re(ρ)",
        ylabel="Im(ρ)",
        aspect=DataAspect(),
        limits=(0,4.5,0,3.5),
        xpanlock=true,
        ypanlock=true,
        xzoomlock=true,
        yzoomlock=true
    )
    parameter_overlay!(pax)
    hlines!(pax,[0];color=(:gray,.3)); vlines!(pax,[0];color=(:gray,.3))
    scatter!(pax,[Point2f(4,0),Point2f(0,2)];color=:gray,markersize=8)
    text!(pax,[Point2f(2.5,.3),Point2f(.2,2.3)];
          text=["real cusp","2i cusp"],fontsize=12)
    parameter = Observable(ComplexF64(initialparameter))
    scatter!(pax,lift(ρ -> [Point2f(real(ρ),imag(ρ))],parameter);color=:crimson,markersize=18)
    ax = Axis(fig[2,2];title="Boundary orbit · w = 1/(z+i)",aspect=DataAspect(),
              backgroundcolor=:black,limits=(-1.1,1.1,-2.1,.1))
    hidedecorations!(ax); hidespines!(ax)
    colsize!(fig.layout,1,Relative(.27))
    controls = GridLayout(fig[3,1:2])
    Label(controls[1,1],"Refined point budget")
    countmenu = Menu(controls[1,2];options=[(string(n),n) for n in budgets],default=findfirst(==(samples),budgets))
    Label(controls[1,3],"Colours")
    colors = Menu(controls[1,4];options=[("Inferno",:inferno),("Magma",:magma),("Viridis",:viridis),("Gray",:grays)])
    reset = Button(controls[1,5];label="Reset view")
    Label(controls[2,1], "Maximum word depth")
    depthmenu = Menu(controls[2,2]; options=RILEY_DEPTHS, default=riley_control_index(RILEY_DEPTHS, depth))
    Label(controls[2,3], "Coordinates")
    coordinatemenu = Menu(controls[2,4:5]; options=RILEY_COORDINATES, default=riley_control_index(RILEY_COORDINATES, coordinates))
    riley_boundary_view!(ax, coordinates)
    xy = Observable(Point2d[])
    valid = Observable(false)
    plot = datashader!(ax,xy;async=false,colormap=colors.selection,local_operation=log1p,visible=valid)
    status = Observable("Preparing preview…")
    Label(fig[4,1:2],status;fontsize=14)
    Label(fig[5,1:2],"Scroll to zoom, drag to pan the fractal. Finite orbit samples; arbitrary parameters need not be discrete.";
          color=:gray40,fontsize=13)
    generation = Ref(0)
    task = Ref{Union{Nothing,Task}}(nothing)
    rendered = Ref((parameter=0.0im,samples=0,depth=0,coordinates=coordinates,preview=true))
    function refresh(ρ;preview=false)
        isfinite(real(ρ)) && isfinite(imag(ρ)) && real(ρ) >= 0 && imag(ρ) >= 0 ||
            throw(ArgumentError("viewer parameter must have finite nonnegative real and imaginary parts"))
        if !parameter_filter(ρ)
            status[] = "ρ = $(round(ρ;digits=4)) rejected by parameter filter; previous selection retained"
            return false
        end
        generation[] += 1
        ticket = generation[]
        parameter[] = ComplexF64(ρ)
        target = parameter[]
        n = preview ? min(Int(countmenu.selection[]),Int(previewpoints)) : Int(countmenu.selection[])
        requesteddepth = depthmenu.selection[]
        coordinate = coordinatemenu.selection[]
        # Hide a previous parameter's geometry until this request completes.
        valid[] = rendered[].parameter == target && rendered[].coordinates == coordinate && !isempty(xy[])
        status[] = "ρ = $(round(target;digits=4)) · generating $n samples…"
        function generate()
            ticket == generation[] || return false
            try
                stream = riley_stream(target; budget=n, depth=requesteddepth)
                count = length(stream)
                chart = riley_chart(coordinate)
                points = Vector{Point2d}(undef,count)
                kept = 0
                for (i,p) in enumerate(stream)
                    z = complexcoordinate(chart(p))
                    if !isnothing(z)
                        q = Point2d(real(z),imag(z))
                        if all(isfinite,q)
                            kept += 1
                            points[kept] = q
                        end
                    end
                    if i % 10_000 == 0
                        background && yield()
                        ticket == generation[] || return false
                        if i % 100_000 == 0
                            status[] = "ρ = $(round(target;digits=4)) · generating $i / $count samples…"
                        end
                    end
                end
                ticket == generation[] || return false
                kept > 0 || throw(ArgumentError("no finite points in the sample"))
                resize!(points,kept)
                xy[] = points
                ticket == generation[] || return false
                rendered[] = (parameter=target,samples=count,depth=stream.depth,coordinates=coordinate,preview=preview)
                valid[] = true
                phase = preview ? "preview" : "refined"
                status[] = "ρ = $(round(target;digits=4)) · $phase · depth $(stream.depth) · $count words (budget $n) · $kept finite points"
                true
            catch err
                err isa Union{ArgumentError,DomainError} || rethrow()
                ticket == generation[] || return false
                valid[] = false
                xy[] = Point2d[]
                status[] = "ρ = $(round(target;digits=4)) · $(sprint(showerror,err))"
                false
            end
        end
        if background
            task[] = @async generate()
            return task[]
        end
        generate()
    end
    on(countmenu.selection) do _
        refresh(parameter[])
    end
    on(depthmenu.selection) do _
        refresh(parameter[])
    end
    on(coordinatemenu.selection) do coordinate
        riley_boundary_view!(ax, coordinate)
        refresh(parameter[])
    end
    on(reset.clicks) do _
        riley_boundary_view!(ax, coordinatemenu.selection[])
    end
    riley_parameter_drag!(fig, pax, parameter, refresh)
    # Closing the window cancels any unfinished sample generation.
    on(events(fig).window_open) do open
        open || (generation[] += 1)
    end
    refresh(initialparameter)
    (;figure=fig,parameteraxis=pax,axis=ax,countmenu,depthmenu,coordinatemenu,colors,reset,parameter,status,
      valid,points=xy,rendered,task,plot,set_parameter! = refresh)
end

# Compatibility with the experimental entry point.
riley_fractal_viewer_streamed(; kwargs...) = riley_fractal_viewer(; kwargs...)
