# Load GLMakie for interaction or CairoMakie for headless exports first.
using Kleinian, Riley, Poincare
isdefined(@__MODULE__, :riley_stream) || include("riley_sampling.jl")

function riley_hull_sample(ρ; samples=30_000, hullsamples=256, depth=:auto,
                           coordinates=:original)
    chart = riley_chart(coordinates)
    stream = riley_stream(ρ; budget=samples, depth)
    hullstream = riley_stream(ρ; budget=hullsamples, depth)
    boundary = Point3d[]
    complexpoints = Point2d[]
    for p in stream
        q = chart(p)
        push!(boundary, Point3d(modelcoordinates(q; model=:klein)))
        z = complexcoordinate(q)
        isnothing(z) && continue
        xy = Point2d(real(z), imag(z))
        all(isfinite, xy) && push!(complexpoints, xy)
    end
    hull = limitsethull((chart(p) for p in hullstream); maxpoints=hullsamples)
    (; hull, boundary, complexpoints, depth=stream.depth, hulldepth=hullstream.depth,
       samples=length(stream))
end

"""
    riley_hull_explorer(; samples=30_000, hullsamples=256, depth=:auto,coordinates=:original)

Click/drag the parameter plane to change ρ. During a drag use up to 3,000
orbit points and 64 hull samples, throttled to at most 8 updates/second;
release refines to the selected sample budget. Each budget selects a complete
reduced-word level, capped by the depth control. The coordinate menu applies
the same Möbius chart to the boundary and hull samples.
Returns controls and `set_parameter!(ρ; preview=false)` for scripted updates.
Optional `parameter_filter(ρ)` rejects selections before changing geometry;
`parameter_overlay!(axis)` draws a parameter-space overlay. `initialparameter`
must pass the filter. These hooks do not change the default unconstrained view.
This explores the two-parabolic family, not a certified map of the Riley slice.
"""
function riley_hull_explorer(;samples=30_000,hullsamples=256,depth=:auto,coordinates=:original,
                              initialparameter=2.0im,parameter_filter=(_ -> true),
                              parameter_overlay! = (_ -> nothing))
    samples >= 1 || throw(ArgumentError("samples must be positive"))
    budgets = [32,64,128,256,512,1024]
    hullsamples in budgets || throw(ArgumentError("hullsamples must be one of $budgets"))
    parameter_filter(initialparameter) || throw(ArgumentError("initial parameter is rejected by the parameter filter"))
    initial = riley_hull_sample(initialparameter;samples,hullsamples,depth,coordinates)
    fig = Figure(size=(1600,780),figure_padding=22)
    Label(fig[1,1:3],"Riley family · drag the parameter to explore",fontsize=25)
    pax = Axis(fig[2,1];title="Parameter ρ · click or drag",xlabel="Re(ρ)",ylabel="Im(ρ)",
               aspect=DataAspect(),limits=(0,4.5,0,3.5),xpanlock=true,ypanlock=true,xzoomlock=true,yzoomlock=true)
    parameter_overlay!(pax)
    hlines!(pax,[0];color=(:gray,.3)); vlines!(pax,[0];color=(:gray,.3))
    scatter!(pax,[Point2f(4,0),Point2f(0,2)];color=:gray,markersize=8)
    text!(pax,[Point2f(2.8,.3),Point2f(.2,2.3)];
          text=["real cusp","2i cusp"],fontsize=13)
    parameter = Observable(ComplexF64(initialparameter))
    marker = lift(ρ -> [Point2f(real(ρ),imag(ρ))],parameter)
    scatter!(pax,marker;color=:crimson,markersize=18)
    cax = Axis(fig[2,2];title="Boundary orbit · w = 1/(z+i)",xlabel="Re(w)",ylabel="Im(w)",
               aspect=DataAspect(),limits=(-1.1,1.1,-2.1,.1))
    hax = Axis3(fig[2,3];title="Sampled convex hull · Klein ball",aspect=:equal,
                azimuth=1.0,elevation=.35,limits=(-1.1,1.1,-1.1,1.1,-1.1,1.1))
    hidedecorations!(hax); hidespines!(hax)
    modelmenu = Menu(fig[3,1:3];options=[("Klein",:klein),("Poincaré ball",:ball),("Upper half-space",:halfspace)])
    coordinatecontrols = GridLayout(fig[7,1:3])
    Label(coordinatecontrols[1,1], "Maximum word depth")
    depthmenu = Menu(coordinatecontrols[1,2]; options=RILEY_DEPTHS, default=riley_control_index(RILEY_DEPTHS, depth))
    Label(coordinatecontrols[1,3], "Coordinates")
    coordinatemenu = Menu(coordinatecontrols[1,4]; options=RILEY_COORDINATES, default=riley_control_index(RILEY_COORDINATES, coordinates))
    pointbudgets = sort!(unique!([3000,10_000,30_000,100_000,Int(samples)]))
    Label(coordinatecontrols[2,1], "Boundary point budget")
    countmenu = Menu(coordinatecontrols[2,2]; options=[(string(n), n) for n in pointbudgets], default=findfirst(==(samples), pointbudgets))
    riley_boundary_view!(cax, coordinates)
    cax.xlabel[] = "Real"
    cax.ylabel[] = "Imaginary"
    xy = Observable(initial.complexpoints)
    xyz = Observable(initial.boundary)
    meshdata = Observable(plotgeometry(initial.hull))
    minbend = Observable(0.0)
    edgepoints(h) = hulledgesgeometry(h;model=modelmenu.selection[],resolution=32,
                                    pleats=true,minangle=deg2rad(minbend[]))
    linepoints = Observable(edgepoints(initial.hull))
    valid = Observable(true)
    cloud2 = datashader!(cax,xy;async=false,colormap=:inferno,local_operation=log1p,visible=valid)
    cloud3 = scatter!(hax,xyz;color=(:darkorange,.55),markersize=2,visible=valid)
    controls = GridLayout(fig[4,1:3])
    Label(controls[1,1],"Hull sample budget")
    slider = Slider(controls[1,2];range=budgets,startvalue=hullsamples)
    budgetlabel = Label(controls[1,3],lift(n -> string(n),slider.value))
    faces = Toggle(controls[1,4];active=true)
    Label(controls[1,5],"Faces")
    wire = Toggle(controls[1,6];active=true)
    Label(controls[1,7],"Pleats")
    Label(controls[2,1],"Minimum bend")
    bendslider = Slider(controls[2,2:6];range=0:1:180,startvalue=0)
    Label(controls[2,7],lift(x -> "$(Int(x))°",bendslider.value))
    on(bendslider.value) do angle
        minbend[] = Float64(angle)
        linepoints[] = edgepoints(state[].hull)
    end
    surface = mesh!(hax,meshdata;color=(:steelblue,.25),transparency=true,
                    visible=lift((v,s)->v&&s,valid,faces.active))
    lines = lines!(hax,linepoints;color=:black,linewidth=1.2,
                         visible=lift((v,s)->v&&s,valid,wire.active))
    state = Ref(initial)
    sampledparameter = Ref(ComplexF64(initialparameter))
    status = Observable("ρ = 2i · $(initial.hull.dimension)D hull · $(length(vertices(initial.hull))) vertices")
    Label(fig[5,1:3],status;fontsize=14)
    Label(fig[6,1:3],"Finite orbit samples; arbitrary parameters need not be discrete. Release to refine. Hulls use a smaller sample.";
          fontsize=13,color=:gray40)
    function updategeometry(data)
        model = modelmenu.selection[]
        geometry = plotgeometry(data.hull;model,resolution=8)
        boundary = Point3d[]
        for k in data.boundary
            p = modelidealpoint(k;model=:klein)
            try
                push!(boundary,Point3d(modelcoordinates(p;model)))
            catch err
                # Half-space infinity has no finite point marker.
                model === :halfspace && err isa DomainError || rethrow()
            end
        end
        meshdata[] = geometry
        xyz[] = boundary
        linepoints[] = edgepoints(data.hull)
        titles = Dict(:klein=>"Klein ball",:ball=>"Poincaré ball",:halfspace=>"Upper half-space")
        hax.title[] = "Sampled convex hull · $(titles[model])"
        if model === :halfspace
            coordinatemenu.selection[] === :compact ?
                limits!(hax,-1.2,1.2,-2.2,.2,0,2.4) : limits!(hax,-3,3,-3,3,0,4)
        else
            limits!(hax,-1.1,1.1,-1.1,1.1,-1.1,1.1)
        end
    end
    on(modelmenu.selection) do _
        parameter[] == sampledparameter[] || return
        try
            updategeometry(state[])
            valid[] = true
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            valid[] = false
            status[] = sprint(showerror,err)
        end
    end
    function refresh(ρ;preview=false)
        isfinite(real(ρ)) && isfinite(imag(ρ)) && real(ρ) >= 0 && imag(ρ) >= 0 ||
            throw(ArgumentError("viewer parameter must have finite nonnegative real and imaginary parts"))
        if !parameter_filter(ρ)
            status[] = "ρ = $(round(ρ;digits=4)) rejected by parameter filter; previous selection retained"
            return false
        end
        parameter[] = ComplexF64(ρ)
        n = preview ? min(countmenu.selection[],3000) : countmenu.selection[]
        budget = preview ? min(Int(slider.value[]),64) : Int(slider.value[])
        try
            data = riley_hull_sample(parameter[];samples=n,hullsamples=budget,
                depth=depthmenu.selection[],coordinates=coordinatemenu.selection[])
            data.hull.dimension >= 2 || throw(ArgumentError("sample has no two-dimensional hull surface"))
            updategeometry(data)
            xy[] = data.complexpoints
            state[] = data
            sampledparameter[] = parameter[]
            valid[] = true
            phase = preview ? "preview" : "refined"
            status[] = "ρ = $(round(parameter[];digits=4)) · $phase · $(data.samples) words at depth $(data.depth) · hull $(data.hull.samplecount) words at depth $(data.hulldepth) · $(data.hull.dimension)D hull · $(length(vertices(data.hull))) vertices"
            return true
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            valid[] = false
            status[] = "ρ = $(round(parameter[];digits=4)) · no current geometry: $(sprint(showerror,err))"
            return false
        end
    end
    on(slider.value) do _
        refresh(parameter[])
    end
    on(depthmenu.selection) do _
        refresh(parameter[])
    end
    on(countmenu.selection) do _
        refresh(parameter[])
    end
    on(coordinatemenu.selection) do coordinate
        riley_boundary_view!(cax, coordinate)
        refresh(parameter[])
    end
    refresh(parameter[])
    riley_parameter_drag!(fig, pax, parameter, refresh)
    (;figure=fig,parameteraxis=pax,complexaxis=cax,hullaxis=hax,modelmenu,depthmenu,coordinatemenu,countmenu,slider,bendslider,faces,wire,
      parameter,status,valid,state,set_parameter! = refresh,plots=(cloud2,cloud3,surface,lines))
end
