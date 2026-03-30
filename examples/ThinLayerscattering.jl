
using SphericalScattering
using LinearAlgebra
using CompScienceMeshes
using Plotly
using StaticArrays
using BEAST
#using OhMyThreads
##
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
## vergleich zu der dünnen dielektrischen Kugel

radien = SVector(0.01-0.01 * 10^(-6),0.01)
sp = LayeredSphere(; radii=radien, filling=SVector(mediumfilling, mediumthinlayer))
Potd = scatteredfield(sp, ex, ScalarPotential(pts))
pototald = field(sp, ex, ScalarPotential(pts))

if round.(Pot, digits=5) == round.(Potd, digits=5)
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


##  comparison thin dielectric sphere and thin impedance sphere
# evaluation points 
σ1 = (60*ε0*10^3)im + 0.48
σ2 = (ε0*10^3)im 
d = 0.001
d = 7*10^-9
σm = 0.0000002
# omega = 10^3
σm = (5.8*ε0*10^3)im +8.7*10^-6
radius = 8.0153
σ1 = (60*ε0*10^-3)im + 0.48/(10^(6)) # cytoplasma
σ1 = 1
σ2 = (ε0*10^-3)im # vakuum...
σ2 = 1.5
d = 0.001
d = 7*10^-3 # thickness of the cell membran
d = 10^-3
σm = 0.0000002
# omega = 10^3 multipliziert mit 1/10^6 um auf micrometer zu kommen
σm = (5.8*ε0*10^-3)im +8.7*10^-12 # cell membran
σm = 10^-6

#mesh = meshsphere(0.00999, 0.0002) # Kugel mit Radius 3, Dreieckkantenlänge 0.6
mesh = meshsphere(radius, 0.4)
#mesh = meshsphere(0.02,0.004)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke
medium2 = Medium(ε0+(1.0)im, 1 + 0im)
medium2 = Medium(σ2, 1 + 0im)
# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(0.0, 0.0, 1.0), embedding=medium2) # incident field, das einfallende Feld

# Thinlayer dielectric sphere
# medium of the thin layer \omega = 10 
mediumthinlayer = Medium(σm, 1 + 0im)
# medium of the inner sphere
mediumfilling = Medium(σ1 , 1.0 + 0im)

sp = DielectricSphereThinImpedanceLayer(radius, d, mediumthinlayer, mediumfilling) # Dielektrische Kugel mit einem Radius von 1
#sp = DielectricSphereThinImpedanceLayer(1, 0.01 , mediumthinlayer, mediumfilling)
#sp = DielectricSphere(0.01,mediumfilling)
Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts)))
Pottomke = real.(scatteredfield(sp, ex, ScalarPotential(pts); mode = "Tomke")) 

# vergleich zu der dünnen dielektrischen Kugel

radien = SVector(radius-d,radius)
sp = LayeredSphere(; radii=radien, filling=SVector(mediumfilling, mediumthinlayer))
Potd = scatteredfield(sp, ex, ScalarPotential(pts))
pototald = field(sp, ex, ScalarPotential(pts))

if round.(Pot, digits=1) == round.(Potd, digits=1)
    println("true")
else
    println("false")
end

err_pot = norm(real.(Pot) - real.(Potd)) ./ norm(real.(Potd))