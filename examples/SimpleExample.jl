using SphericalScattering
using LinearAlgebra
using CompScienceMeshes
#using PlotlyJS
using StaticArrays
using BEAST
  
mesh = meshsphere(3.0, 0.6) # Kugel mit Radius 3, Dreieckkantenlänge 0.6

basis = lagrangecxd0(mesh) # konstante Funktionen auf den einzelnen Dreiecken
pts = basis.pos # Mittelpunkt der Dreicke
medium = Medium(1.0, 1.0)
ex = UniformField(; amplitude=1.0,direction=SVector(0.0, 1.0, 0.0),embedding=medium) # incident field, das einfallende Feld
medium = Medium(1.0, 1.0) # Medium der Kugel
sp = DielectricSphere(1.0, medium) # Dielektrische Kugel mit einem Radius von 1
FF = scatteredfield(sp, ex, ElectricField(pts)) # berechne das Feld der Kugel 
plot(patch(mesh, norm.(FF))) # plot Absolutwert

plot(patch(mesh, real.(getindex.(FF, 1)))) # plot x-Komponente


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
##
Pot = real.(scatteredfield(sp, ex, ScalarPotential(pts))) # Potential berechnen
plot(patch(mesh, Pot)) # plot Potential



###

R1 = 2 
R2= 3
e1 = 4
e2 = 5
e3 = 6
E0 = 7


C = (3*E0*e1*(-e2+e3)*R1^3*R2^3)/((2*e1+e2)*(2*e2+e3)*R1^3+2*(e1-e2)*(e2-e3)*R2^3)
C1 = (e1*E0*R1^3/(2*e1)+E0*R1)/((1/R1)*(e2/(2*e1))*((R1^3/R2^3)*((e3+2*e2)/(e2-e3))+2)+(1/R2^3*(e3+2*e2)/(e2-e3)*R1)+1/R1^2)

