using SphericalScattering
using LinearAlgebra
using CompScienceMeshes
using PlotlyJS
using StaticArrays
using BEAST
#using OhMyThreads

function plotresults(mesh::Mesh, field, type)
    if type == "norm"
        plot(patch(mesh, norm.(field)))
    elseif type == "vectorfield"
        plot(
            cone(;
                x=getindex.(pts, 1),
                y=getindex.(pts, 2),
                z=getindex.(pts, 3),
                u=real.(getindex.(field, 1)),
                v=real.(getindex.(field, 2)),
                w=real.(getindex.(field, 3)),
            ),
        )
    elseif type in (1, 2, 3)
        plot(patch(mesh, real.(getindex.(FF, type))))
    else
        plot(patch(mesh, field))
    end


end

# evaluation points
mesh = meshsphere(3.0, 0.6) # Kugel mit Radius 3, Dreieckkantenlänge 0.6
r = 1.000001
mesh = meshsphere(r, 0.2 * r)
#mesh = meshsphere(0.5, 0.05)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke

# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(0.0, 0.0, 1.0), embedding=Medium(3.0, 1.0))
#ex = UniformField(; amplitude=1.0, direction=SVector(0.0, 0.0, 1.0)) # incident field, das einfallende Feld


# kleinste Kugel
medium3 = Medium(1.0, 1.0)
medium2 = Medium(2.0, 2.0)
radien = SVector(1.0 - 0.2, 1.0, 2.0 - 0.1, 2.0)
thickness = SVector(0.1, 0.2)
thinlayer1 = Medium(0.0000001, 1.0)
thinlayer2 = Medium(0.0000001, 2.0)

spl = LayeredSphere(; radii=radien, filling=SVector(medium3, thinlayer2, medium2, thinlayer1))
medium3 = Medium(1.0, 1.0)
medium2 = Medium(2.0, 2.0)
radien = SVector(1.0, 2.0)
thickness = SVector(0.1, 0.2)
#thinlayer1 = Medium(1.0, 1.0)
#thinlayer2 = Medium(2.0, 2.0)
sp = MultiDielectricSphereThinImpedanceLayer(;
    radii=radien, thicknesses=thickness, thinlayers=SVector(thinlayer1, thinlayer2), filling=SVector(medium3, medium2)
)


Potl = real.(scatteredfield(sp, ex, ScalarPotential(pts)))
Pot = real.(scatteredfield(spl, ex, ScalarPotential(pts)))

plotresults(mesh, Potl, "pot")

if round.(Pot, digits=2) == round.(Potl, digits=2)
    println("true")
else
    println("false")
end


errorn = norm(Potl - Pot) / norm(Pot)
#errorn = maximum(abs(-Potl .+ Pot))


##
radius = 1.0
medium = Medium(2.0, 2.0)
mediumthinlayer = Medium(2.0, 2.0)
thickness = 0.1
spt = DielectricSphereThinImpedanceLayer(radius, thickness, mediumthinlayer, medium)

spd = DielectricSphere(1.0, medium)

Pott = real.(scatteredfield(spt, ex, ScalarPotential(pts); mode="Tomke"))
Pot = real.(scatteredfield(spt, ex, ScalarPotential(pts)))
Potd = real.(scatteredfield(spd, ex, ScalarPotential(pts)))

if round.(Pott, digits=5) == round.(Pot, digits=5)
    println("true")
else
    println("false")
end

plotresults(mesh, Pot, "pot")
plotresults(mesh, Potd, "pot")
