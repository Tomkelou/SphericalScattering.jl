using SphericalScattering
using LinearAlgebra
using CompScienceMeshes
using PlotlyJS
using StaticArrays
using BEAST

mesh = meshsphere(3, 0.6) # Kugel mit Radius 3, Dreieckkantenlänge 0.6

basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke
ex = UniformField(; amplitude=1.0) # incident field, das einfallende Feld
medium = Medium(1.0, 1.0) # Medium der Kugel
sp = DielectricSphere(1.0, medium) # Dielektrische Kugel mit einem Radius von 1
FF = scatteredfield(sp, ex, ElectricField(pts)) # berechne das Feld der Kugel 

plot(patch(mesh, real.(getindex.(FF, 1)))) # plot x-Komponente

plot(patch(mesh, norm.(FF))) # plot Absolutwert
plot(
    cone(;
        x=getindex.(pts, 1),
        y=getindex.(pts, 2),
        z=getindex.(pts, 3),
        u=real.(getindex.(FF, 1)),
        v=real.(getindex.(FF, 2)),
        w=real.(getindex.(FF, 3)),
    ),
)

Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts))) # Potential berechnen
plot(patch(mesh, Pot)) # plot Potential

plotff(FF, points_sph; scale="linear", normalize=true, type="abs")








abstract type LegendrePoly end

struct lagrangecxd0{F,I} <: LegendrePoly
    mesh::F
    pos::I
end

function lagrangecxd0(mesh::F)
    for (id, element) in enumerate(mesh.faces)
        midpoint = (1 / 3) * (mesh.vertices[element[1]] + mesh.vertices[element[2]] + mesh.vertices[element[3]])


    end




    return LagrangeCXD0(mesh, pts)
end



mesh = meshsphere(3.0, 0.6) # Kugel mit Radius 3, Dreieckkantenlänge 0.6

A = reduce(hcat, mesh.vertices)
xs, ys, zs = A[1, :], A[2, :], A[3, :]


facesid = reduce(hcat, mesh.faces)
is, js, ks = facesid[1, :], facesid[2, :], facesid[3, :]
is = is .- 1 # Indizes von Julia (1-based) nach Plotly (0-based)
js = js .- 1
ks = ks .- 1

V = mesh.vertices
n = length(mesh.faces)
midpoint = Vector{SVector{3,Float64}}(undef, n)
for (id, f) in enumerate(mesh.faces)
    midpoint[id] = (V[f[1]] + V[f[2]] + V[f[3]]) / 3
    println("Face $id -> centroid: ", midpoint[id])
end

ex = UniformField(; amplitude=1.0)
medium = Medium(1.0, 1.0)
sp = DielectricSphere(1.0, medium)
FF = scatteredfield(sp, ex, ElectricField(midpoint))


for (id, f) in enumerate(mesh.faces)
    midpoint[id] = (V[f[1]] + V[f[2]] + V[f[3]]) / 3
    println("Face $id -> centroid: ", midpoint[id])
end
m = reduce(hcat, midpoint)
midpointx, midpointy, midpointz = m[1, :], m[2, :], m[3, :]

plt = Plot([
    scatter3d( x=xs, y=ys, z=zs, mode="markers", marker=attr(; size=4, color="red")),
    scatter3d( x=midpointx, y=midpointy, z=midpointz, mode="markers", marker=attr(; size=4, color="green")),
    mesh3d(;
        x=xs,
        y=ys,
        z=zs,
        i=is, # Indizes von Julia (1-based) nach Plotly (0-based)
        j=js,
        k=ks,
        opacity=0.5,
        color="lightblue",
    ),
])

display(plt)


plot(
    mesh3d(;
        x=[0, 1, 2, 0],
        y=[0, 0, 1, 2],
        z=[0, 2, 0, 1],
        colorbar_title="z",
        colorscale=[
            [0, "gold"],
            [0.5, "mediumturquoise"],
            [1, "magenta"],
        ],

        # Intensity of each vertex, which will be interpolated and color-coded

        intensity=[0, 0.33, 0.66, 1],

        # i, j and k give the vertices of triangles

        # here we represent the 4 triangles of the tetrahedron surface

        i=[0, 0, 0, 1],
        j=[1, 2, 3, 2],
        k=[2, 3, 1, 3],
        name="y",
        showscale=true,
    ),
)