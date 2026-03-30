using SphericalScattering
using StaticArrays
using BEAST
using LinearAlgebra
using CompScienceMeshes
using PlotlyJS
#include(joinpath("/home/vq2379/Code_Masterarbeit/BEMspheres", "helper.jl"))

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
        plot(patch(mesh, real.(getindex.(field, type))))
    else
        plot(patch(mesh, field))
    end


end

##

cellvalues = realisticcellvalues(; unit="mu", numberoflayers=3, frequency=10^-3)
σ1 = get(cellvalues, "σ", 3)[4] # innen

σ2 = get(cellvalues, "σ", 3)[3]
σpcm = get(cellvalues, "σ", 3)[2]
σ3 = get(cellvalues, "σ", 3)[1]

σm1 = get(cellvalues, "σm", 3)[2]
σm2 = get(cellvalues, "σm", 3)[1]

dcell = get(cellvalues, "d", 3)[1]
dnuc = get(cellvalues, "d", 3)[2]
radiencell = get(cellvalues, "radien", 3)
# nucleus, cytopls, pcm
radien = SVector(radiencell[3] - dnuc, radiencell[3], radiencell[2] - dcell, radiencell[2], radiencell[1])

w = 10^-3
embedding = Medium((-σ3 / w)im, 1.0)

filling1 = Medium((-σ1 / w)im, 1.0) # Medium der Kugel
filling2 = Medium((-σ2 / w)im, 1.0)
fillingpcm = Medium((-σpcm / w)im, 1.0)

mediumthinlayer1 = Medium((-σm1 / w)im, 1 + 0im)
mediumthinlayer2 = Medium((-σm2 / w)im, 1 + 0im)

thickness = SVector(dnuc, dcell)

# incident field
ex = UniformField(; amplitude=1.0, direction=SVector(0.0, 0.0, 1.0), embedding=embedding)

##
# evaluation points
a = [12.0, 8.6, 7.6, 3.5]
for (index, value) in enumerate(a)
    mesh = meshsphere(value, 0.15 * value) # Kugel mit Radius 3, Dreieckkantenlänge 0.6
    #mesh = meshsphere(3.5, 0.6)
    #mesh = meshsphere(7.6,0.15*7.6)
    #mesh = meshsphere(8.6,0.15*7.6)
    basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
    pts = basis.pos # Mittelpunkt der Dreicke
    # nucleus, cytopls, pcm
    radiendsw = SVector(radien[2], radien[4], radien[5])
    spdsw = DoubleShellWallsphere(;
        radii=radiendsw,
        thicknesses=thickness,
        thinlayers=SVector(mediumthinlayer1, mediumthinlayer2),
        filling=SVector(filling1, filling2, fillingpcm),
    )

    sp3l = LayeredSphere(; radii=radien, filling=SVector(filling1, mediumthinlayer1, filling2, mediumthinlayer2, fillingpcm))
    Pot = real.(scatteredfield(spdsw, ex, ScalarPotential(pts)))

    Potm = real.(scatteredfield(sp3l, ex, ScalarPotential(pts)))
    #plotresults(mesh, Potm, "pot")
    #plotresults(mesh, Pot, "pot")

    if round.(Pot, digits=1) == round.(Potm, digits=1)
        println("true")
    else
        println("false")
    end


    #errorn = norm(Pot - Potm) / norm(Potm)
    errord = norm(Pot - Potm) / norm(Potm)
    errorn = maximum(-Pot .+ Potm)
    errorabs = maximum(abs.(Potm .- Pot))
    @show value, errord
    #
end
#unipot = real.(field(ex, ScalarPotential(pts))) .- Pot
#plotresults(mesh, unipot, "pot")
##
value = 13.0
mesh = meshsphere(value, 0.15 * value)
basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos
radiendsw = SVector(radien[2], radien[4], radien[5])
spdsw = DoubleShellWallsphere(;
    radii=radiendsw,
    thicknesses=thickness,
    thinlayers=SVector(mediumthinlayer1, mediumthinlayer2),
    filling=SVector(filling1, filling2, fillingpcm),
)
sp3l = LayeredSphere(; radii=radien, filling=SVector(filling1, mediumthinlayer1, filling2, mediumthinlayer2, fillingpcm))
FFw = scatteredfield(spdsw, ex, ElectricField(pts))

FFlw = real.(scatteredfield(sp3l, ex, ElectricField(pts)))
plot(patch(mesh, norm.(FFw)))
plot(patch(mesh, norm.(FFlw)))
plotresults(mesh, FFw, 3)
plotresults(mesh, FFlw, 1)

errord = norm(norm(FFw) - norm(FFlw)) / norm(FFlw)
