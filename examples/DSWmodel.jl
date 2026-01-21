using SphericalScattering
using StaticArrays
using BEAST
using CompScienceMeshes
using PlotlyJS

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
mesh = meshsphere(4.0, 0.6) # Kugel mit Radius 3, Dreieckkantenlänge 0.6
mesh = meshsphere(0.5, 0.6)
#mesh = meshsphere(0.5,0.05)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke

# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(1.0, 0.0, 0.0))

medium3 = Medium(1.0, 1.0)
medium2 = Medium(2.0, 2.0)
radien = SVector(1.0, 2.0)
thickness = SVector(0.1, 0.2)
thinlayer1 = Medium(1.0, 1.0)
thinlayer2 = Medium(2.0, 2.0)

spl = LayeredSphere(; radii=radien, filling=SVector(medium3, medium2))

sp = MultiDielectricSphereThinImpedanceLayer(;
    radii=radien, thicknesses=thickness, thinlayers=SVector(thinlayer1, thinlayer2), filling=SVector(medium3, medium2)
)
##
radien = SVector(1.0, 2.0, 3.0)
spdsw = DoubleShellWallsphere(;
    radii=radien, thicknesses=thickness, thinlayers=SVector(thinlayer1, thinlayer2), filling=SVector(medium3, medium2, medium3)
)
spl = LayeredSphere(; radii=radien, filling=SVector(medium3, medium2, medium3))
Pot = real.(scatteredfield(spdsw, ex, ScalarPotential(pts)))

Potm = real.(scatteredfield(spl, ex, ScalarPotential(pts)))
plotresults(mesh, Potm, "pot")

if round.(Pot, digits=3) == round.(Potm, digits=3)
    println("true")
else
    println("false")
end
