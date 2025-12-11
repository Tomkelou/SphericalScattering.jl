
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
mesh = meshsphere(0.00999, 0.0002) # Kugel mit Radius 3, Dreieckkantenlänge 0.6
#mesh = meshsphere(3.0, 0.4)
#mesh = meshsphere(0.02,0.004)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke

# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(0.0, 0.0, 1.0)) # incident field, das einfallende Feld

# Thinlayer dielectric sphere
# medium of the thin layer \omega = 10 
mediumthinlayer = Medium(10^(-2) * 0.01 * 10^(-6) - (10 * 0.01 * 10^(-6) / 10)im, 1 + 0im)
# medium of the inner sphere
mediumfilling = Medium(80 * ε0 - (0.5 / 10)im, 1.0 + 0im)

sp = DielectricSphereThinImpedanceLayer(0.01, 0.01 * 10^(-6), mediumthinlayer, mediumfilling) # Dielektrische Kugel mit einem Radius von 1
#sp = DielectricSphereThinImpedanceLayer(1, 0.01 , mediumthinlayer, mediumfilling)
#sp = DielectricSphere(0.01,mediumfilling)
Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts)))
Pottomke = real.(scatteredfield(sp, ex, ScalarPotential(pts); mode = "Tomke")) 
if Pot == Pottomke
    println("true")
else
    println("false")
end



##
FFtomke = scatteredfield(sp, ex, ElectricField(pts); mode = "Tomke") 
FF = scatteredfield(sp, ex, ElectricField(pts))# berechne das Feld der Kugel 
plotresults(mesh, FF, "norm")
if norm(FFtomke) == norm(FF)
    println("E-Field true")
else
    println("E-Field false")
end

##
totalfield = field(sp, ex, ElectricField(pts))

plotresults(mesh, totalfield, "vectorfield")

##
Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts)))
Pottomke = real.(scatteredfield(sp, ex, ScalarPotential(pts); mode = "Tomke")) # Potential berechnen
# plot Potential
plotresults(mesh, Pot, "pot")

A = E0 * R^3 * (R * ε2 * εn - R * ε1 * εn - Δ * ε1 * ε2) / (R * ε2 * εn + 2 * ε1 * εn * R + 2 * ε1 * ε2 * Δ)