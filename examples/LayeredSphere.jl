using SphericalScattering
using LinearAlgebra
using CompScienceMeshes
using PlotlyJS
using StaticArrays
using BEAST
using OhMyThreads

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
mesh = meshsphere(1.5, 0.4)
mesh = meshsphere(0.5, 0.05)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke

# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(1.0, 0.0, 0.0)) # incident field, das einfallende Feld

# kleinste Kugel
medium3 = Medium(2.0, 2.0)
medium2 = Medium(2.0, 2.0)
radien = SVector(1.0, 2.0)

sp = LayeredSphere(; radii=radien, filling=SVector(medium3, medium2))

Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts)))

spd = DielectricSphere(1.0, medium2)

#Pott = real.(scatteredfield(spt, ex, ScalarPotential(pts)))
Potd = real.(scatteredfield(spd, ex, ScalarPotential(pts)))


Pottomke = real.(scatteredfield(sp, ex, ScalarPotential(pts); mode="Tomke"))

if Pot == Potd
    println("true")
else
    println("false")
end

if round.(Pot, digits=13) == round.(Potd, digits=13)
    println("true")
else
    println("false")
end
plotresults(mesh, Pottomke, "pot")