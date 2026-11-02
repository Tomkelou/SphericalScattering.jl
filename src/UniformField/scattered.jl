
"""
    scatteredfield(sphere::Sphere, excitation::PlaneWave, quantity::Field; parameter::Parameter=Parameter())

Compute the electric field scattered by a sphere, for an incident uniform field.
"""
function scatteredfield(sphere::Sphere, excitation::UniformField, quantity::Field; parameter::Parameter=Parameter(), kwargs...)

    F = zeros(fieldType(quantity), size(quantity.locations))

    points = quantity.locations
    p = progress(length(points))

    # --- compute field in Cartesian representation
    @tasks for ind in eachindex(points)
        if get(kwargs, :mode, nothing) == "Tomke"
            F[ind] = scatteredfield2(sphere, excitation, points[ind], quantity; parameter=parameter)

        else
            F[ind] = scatteredfield(sphere, excitation, points[ind], quantity; parameter=parameter)

        end
        next!(p)
    end
    finish!(p)

    return F
end


function scatteredfield(
    sphere::MultiDielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::ScalarPotential;
    parameter::Parameter=Parameter(),
)
    E0 = excitation.amplitude

    r = norm(point)

    cosθ = dot(excitation.direction, point) / r
    numberoflayers = numlayers(sphere)
    currentlayer = layer(sphere, r)


    numcoeff = 2 * (numberoflayers - 1)

    # allocate coefficient array with a complex element type to avoid
    # inexact conversion when media parameters are complex
    Tcoeff = promote_type(typeof(excitation.amplitude), ComplexF64)
    coeff = zeros(Tcoeff, numcoeff)

    scattercoeff!(sphere, excitation, coeff)
    #@show(length(coeff), numcoeff, coeff[1], coeff[2], coeff[3], coeff[4])
    if currentlayer == 1
        #println("nucleus")
        # inner sphere
        ϕinner = coeff[numcoeff] * r * cosθ + E0 * r * cosθ
        return ϕinner
    elseif currentlayer == numberoflayers
        #println("suspension")
        # outside
        ϕout = (coeff[1] / r^2) * cosθ
        return ϕout
    else
        #println("cytoplasm")
        n = numberoflayers - currentlayer
        i = Int(0.5 * n * (n + 1))
        ϕn = (coeff[2] * r + coeff[3] / r^2) * cosθ + E0 * r * cosθ
        return ϕn
    end

end


function scatteredfield(
    sphere::MultiDielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::ElectricField;
    parameter::Parameter=Parameter(),
)
    E0 = excitation.amplitude

    r = norm(point)

    cosθ = dot(excitation.direction, point) / r
    numberoflayers = numlayers(sphere)
    currentlayer = layer(sphere, r)


    numcoeff = 2 * (numberoflayers - 1)
    cosθ = dot(excitation.direction, point) / r
    #sinθ = sqrt(1 - cosθ^2)
    sinθ = norm(cross(excitation.direction, point)) / r
    point = cart2sph(point)
    # allocate coefficient array with a complex element type to avoid
    # inexact conversion when media parameters are complex
    Tcoeff = promote_type(typeof(excitation.amplitude), ComplexF64)
    coeff = zeros(Tcoeff, numcoeff)

    scattercoeff!(sphere, excitation, coeff)
    #@show(length(coeff), numcoeff, coeff[1], coeff[2], coeff[3], coeff[4])
    if currentlayer == 1
        #println("nucleus")
        # inner sphere
        ϕinner = coeff[numcoeff] * r * cosθ + E0 * r * cosθ

        E = SVector(-(E0 + coeff[numcoeff]) * cosθ, (E0 + coeff[numcoeff]) * sinθ, 0.0)
        Erot = rotate(excitation, [E]; inverse=false)[1] # rotate the E Field in relation to the excitation.dircetion
        E_cart = convertSpherical2Cartesian(Erot, point) # convert the E field vector to spherical coorrdinates
        return E_cart
    elseif currentlayer == numberoflayers
        #println("suspension")
        # outside
        ϕout = (coeff[1] / r^2) * cosθ
        error("this calculation does not exist")
        return ϕout
    else
        #println("cytoplasm")
        n = numberoflayers - currentlayer
        i = Int(0.5 * n * (n + 1))
        ϕn = (coeff[2] * r + coeff[3] / r^2) * cosθ + E0 * r * cosθ
        error("this calculation does not exist")
        return ϕn
    end

end


function scattercoeff!(sp::MultiDielectricSphereThinImpedanceLayer, ex::UniformField, coeff)

    if length(coeff) == 4
        e1 = ex.embedding.ε
        e2 = sp.filling[2].ε
        e3 = sp.filling[1].ε
        R1 = sp.radii[2]
        R2 = sp.radii[1]
        cm1 = sp.thinlayers[2].ε / sp.thicknesses[2]
        cm2 = sp.thinlayers[1].ε / sp.thicknesses[1]
        E0 = ex.amplitude
        Nenner = (
            2 * e2 * e3 * R1^3 * (cm1 * e2 * R1 + 2 * e1 * (e2 + cm1 * R1)) +
                cm2 * (2 * e2 + e3) * R1^3 * (cm1 * e2 * R1 + 2 * e1 * (e2 + cm1 * R1)) * R2 -
                2 * e2 * e3 * (2 * e1 * e2 - cm1 * e1 * R1 + cm1 * e2 * R1) * R2^3 -
                2 * cm2 * (e2 - e3) * (2 * e1 * e2 - cm1 * e1 * R1 + cm1 * e2 * R1) * R2^4
        )


        coeff[1] =
            (
                E0 *
                    R1^3 *
                    (
                        -2 * e2 * e3 * R1^3 * (e1 * e2 + cm1 * (e1 - e2) * R1) +
                            cm2 * (2 * e2 + e3) * R1^3 * (cm1 * e2 * R1 - e1 * (e2 + cm1 * R1)) * R2 +
                            e2 * e3 * (2 * e1 * e2 - cm1 * (e1 + 2 * e2) * R1) * R2^3 +
                            cm2 * (e2 - e3) * (2 * e1 * e2 - cm1 * (e1 + 2 * e2) * R1) * R2^4
                    )
            ) / Nenner
        #coeff[2] = -(E0 * R1^3 * (cm1 * R1 + 2 * ε1 * (1 - ε1 + cm1 * R1)) * (cm2 * ε3 * R2 + 2 * ε2 * (ε3 + cm2 * R2))) / Nenner
        coeff[2] = -((3 * cm1 * E0 * e1 * R1^4 * (cm2 * e3 * R2 + 2 * e2 * (e3 + cm2 * R2))) / Nenner)

        coeff[3] = -(3 * cm1 * E0 * e1 * R1^4 * R2^3 * (e2 * e3 + cm2 * (e2 - e3) * R2)) / Nenner

        coeff[4] = -(9 * cm1 * cm2 * E0 * e1 * e2 * R1^4 * R2) / Nenner


    end


end




function scatteredfield(
    sphere::Union{DoubleShellWallsphere,SingleShellWallsphere}, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter()
)
    E0 = excitation.amplitude

    r = norm(point)

    cosθ = dot(excitation.direction, point) / r
    numberoflayers = numlayers(sphere)
    currentlayer = layer(sphere, r)

    numcoeff = 2 * (numberoflayers - 1)

    # allocate coefficient array with a complex element type to avoid
    # inexact conversion when media parameters are complex
    Tcoeff = promote_type(typeof(excitation.amplitude), ComplexF64)
    coeff = zeros(Tcoeff, numcoeff)

    scattercoeff!(sphere, excitation, coeff)
    #@show(length(coeff), numcoeff, coeff[1], coeff[2], coeff[3], coeff[4], coeff[5], coeff[6])
    if currentlayer == 1
        # inner sphere

        ϕinner = coeff[numcoeff] * r * cosθ + E0 * r * cosθ
        return ϕinner
    elseif currentlayer == numberoflayers

        # outside
        ϕout = (coeff[1] / r^2) * cosθ
        return ϕout
    else
        n = numberoflayers - currentlayer
        i = Int(0.5 * n * (n + 1))
        ϕn = (coeff[i+1] * r + coeff[i+2] / r^2) * cosθ + E0 * r * cosθ
        return ϕn
    end

end


function scatteredfield(
    sphere::Union{SingleShellWallsphere,DoubleShellWallsphere},
    excitation::UniformField,
    point,
    quantity::ElectricField;
    parameter::Parameter=Parameter(),
)
    r = norm(point)
    numberOfLayers = numlayers(sphere)
    currentLayer = layer(sphere, r)

    numberOfCoefficients = 2 * (numberOfLayers - 1)
    coefficientType = promote_type(
        typeof(excitation.amplitude), ComplexF64
    )
    coefficients = zeros(coefficientType, numberOfCoefficients)

    scattercoeff!(
        sphere, excitation, coefficients
    )

    direction = excitation.direction
    amplitude = excitation.amplitude

    if currentLayer == 1
        # Innerster Bereich:
        # Φs = (coefficients[end] + amplitude) * dot(direction, point)
        # Auch im Ursprung wohldefiniert, ohne Division durch r.
        return -(coefficients[end] + amplitude) * direction

    elseif currentLayer == numberOfLayers
        # Außenbereich:
        # Φs = coefficients[1] * dot(direction, point) / r^3
        a = zero(coefficientType)
        b = coefficients[1]

    else
        # Zwischenbereiche, von außen nach innen:
        # coefficients[2:3], danach coefficients[4:5].
        coefficientIndex = 2 * (numberOfLayers - currentLayer)

        a = coefficients[coefficientIndex] + amplitude
        b = coefficients[coefficientIndex+1]
    end

    radialDirection = point / r

    return -a * direction +
        (b / r^3) * (
        3 * dot(direction, radialDirection) * radialDirection -
            direction
    )
end
#=function scatteredfield(
    sphere::Union{DoubleShellWallsphere,SingleShellWallsphere}, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter()
)
    # calculates the electric field outside the sphere (in the suspension) not inside the sphere!!!!

    ### #
    #E0 = excitation.amplitude
    #R = sphere.radius
    r = norm(point)
    numberoflayers = numlayers(sphere)
    currentlayer = layer(sphere, r)
    numcoeff = 2 * (numberoflayers - 1)

    Tcoeff = promote_type(typeof(excitation.amplitude), ComplexF64)
    coeff = zeros(Tcoeff, numcoeff)

    scattercoeff!(sphere, excitation, coeff)


    # point and excitation.direction are given in cartesian coordinates
    cosθ = dot(excitation.direction, point) / r
    #sinθ = sqrt(1 - cosθ^2)
    sinθ = norm(cross(excitation.direction, point)) / r

    # convert point to Spherical coordinates

    point = cart2sph(point)

    if currentlayer != numberoflayers
        error("inside the cell there is no electrical field defined") # convert the E field vector to spherical coorrdinates

    end
    E = SVector(2 * (coeff[1] / r^3) * cosθ, (coeff[1] / r^3) * sinθ, 0.0)

    Erot = rotate(excitation, [E]; inverse=false)[1]
    Erot = rotate(excitation, [E]; inverse=true)[1]
    #E_cart = convertSpherical2Cartesian(Erot, point)
    E_cart = convertSpherical2Cartesian(Erot, point)
    E = convertSpherical2Cartesian(E, point)
    return E
    ####

end
=#

function scattercoeff!(sp::SingleShellWallsphere, ex::UniformField, coeff)

    e1 = ex.embedding.ε # suspension
    e2 = sp.filling[2].ε # pcm
    e3 = sp.filling[1].ε # cytoplasm


    R1 = sp.radii[2] # pcm
    R2 = sp.radii[1] # cellmembrane

    cm2 = sp.thinlayer[1].ε / sp.thickness[1]

    E0 = ex.amplitude
    # Hilfsvariable
    t = R2^3 * (e2*e3 + cm2*R2*(e2 - e3)) /
        (2*e2*e3 + cm2*R2*(e3 + 2*e2))

    # Koeffizienten
    B = -3*e1*E0 /
        (2*e1 + e2 + 2*(e1 - e2)*t/R1^3)

    C = t*B

    A = R1^3*(B + E0) + C

    D = (e2/e3)*(B - 2*C/R2^3)

    coeff[1] = A
    coeff[2] = B
    coeff[3] = C
    coeff[4] = D

    return coeff

end

function scattercoeff!(sp::DoubleShellWallsphere, ex::UniformField, coeff)
    if length(coeff) == 6

        e1 = ex.embedding.ε # suspension
        e2 = sp.filling[3].ε # pcm
        e3 = sp.filling[2].ε # cytoplasm
        e4 = sp.filling[1].ε # nucleus

        R1 = sp.radii[3]    # pcm
        R2 = sp.radii[2]    # cellmembrane
        R3 = sp.radii[1] # nuclear envelope
        cm2 = sp.thinlayers[2].ε / sp.thicknesses[2] # cellmembrane
        cm3 = sp.thinlayers[1].ε / sp.thicknesses[1] # nuclear envelope

        #@show e1, e2, sp.thinlayers[1].ε, e3, sp.thinlayers[2].ε, e4
        #@show sp.thicknesses[1], sp.thicknesses[2]
        E0 = ex.amplitude
        den =
            2 *
                e1 *
                (
                    e2 *
                        (2 * R1^3 + R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                ) +
                e2 * (
                2 *
                    e2 *
                    (R1^3 - R2^3) *
                    (
                        2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                            cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                            e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                            cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                    ) + cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
            )
        coeff[1] =
            -(
                E0 *
                    R1^3 *
                    (
                        e1 * (
                            e2 *
                                (2 * R1^3 + R2^3) *
                                (
                                    2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                        cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                        e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                        cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                                ) +
                                cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                        ) -
                            e2 * (
                            2 *
                                e2 *
                                (R1^3 - R2^3) *
                                (
                                    2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                        cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                        e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                        cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                                ) +
                                cm2 *
                                e3 *
                                R2 *
                                (R1^3 + 2 * R2^3) *
                                (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                        )
                    )
            ) / den
        coeff[1] =
            -(
                E0 *
                    R1^3 *
                    (
                        e1 * (
                            e2 *
                                (2 * R1^3 + R2^3) *
                                (
                                    2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                        cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                        e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                        cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                                ) +
                                cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                        ) -
                            e2 * (
                            2 *
                                e2 *
                                (R1^3 - R2^3) *
                                (
                                    2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                        cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                        e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                        cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                                ) +
                                cm2 *
                                e3 *
                                R2 *
                                (R1^3 + 2 * R2^3) *
                                (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                        )
                    )
            ) / (
                2 *
                    e1 *
                    (
                        e2 *
                            (2 * R1^3 + R2^3) *
                            (
                                2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                    cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                    e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                    cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                            ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                    ) +
                    e2 * (
                    2 *
                        e2 *
                        (R1^3 - R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) +
                        cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                )
            )


        coeff[2] =
            -(
                3 *
                    E0 *
                    e1 *
                    R1^3 *
                    (
                        2 * e3 * e4 * R2^3 * (cm2 * e3 * R2 + 2 * e2 * (e3 + cm2 * R2)) +
                            cm3 * (2 * e3 + e4) * R2^3 * (cm2 * e3 * R2 + 2 * e2 * (e3 + cm2 * R2)) * R3 -
                            2 * e3 * e4 * (2 * e2 * e3 - cm2 * e2 * R2 + cm2 * e3 * R2) * R3^3 -
                            2 * cm3 * (e3 - e4) * (2 * e2 * e3 - cm2 * e2 * R2 + cm2 * e3 * R2) * R3^4
                    )
            ) / den

        coeff[2] =
            -(
                3 *
                    E0 *
                    e1 *
                    R1^3 *
                    (
                        2 * e3 * e4 * R2^3 * (cm2 * e3 * R2 + 2 * e2 * (e3 + cm2 * R2)) +
                            cm3 * (2 * e3 + e4) * R2^3 * (cm2 * e3 * R2 + 2 * e2 * (e3 + cm2 * R2)) * R3 -
                            2 * e3 * e4 * (2 * e2 * e3 - cm2 * e2 * R2 + cm2 * e3 * R2) * R3^3 -
                            2 * cm3 * (e3 - e4) * (2 * e2 * e3 - cm2 * e2 * R2 + cm2 * e3 * R2) * R3^4
                    )
            ) / (
                2 *
                    e1 *
                    (
                        e2 *
                            (2 * R1^3 + R2^3) *
                            (
                                2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                    cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                    e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                    cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                            ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                    ) +
                    e2 * (
                    2 *
                        e2 *
                        (R1^3 - R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) +
                        cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                )
            )

        coeff[3] =
            -(
                3 *
                    E0 *
                    e1 *
                    R1^3 *
                    R2^3 *
                    (
                        2 * e3 * e4 * R2^3 * (e2 * e3 + cm2 * (e2 - e3) * R2) +
                            cm3 * (2 * e3 + e4) * R2^3 * (e2 * e3 + cm2 * (e2 - e3) * R2) * R3 +
                            e3 * e4 * (-2 * e2 * e3 + cm2 * (e2 + 2 * e3) * R2) * R3^3 +
                            cm3 * (e3 - e4) * (-2 * e2 * e3 + cm2 * (e2 + 2 * e3) * R2) * R3^4
                    )
            ) / den

        coeff[3] =
            -(
                3 *
                    E0 *
                    e1 *
                    R1^3 *
                    R2^3 *
                    (
                        2 * e3 * e4 * R2^3 * (e2 * e3 + cm2 * (e2 - e3) * R2) +
                            cm3 * (2 * e3 + e4) * R2^3 * (e2 * e3 + cm2 * (e2 - e3) * R2) * R3 +
                            e3 * e4 * (-2 * e2 * e3 + cm2 * (e2 + 2 * e3) * R2) * R3^3 +
                            cm3 * (e3 - e4) * (-2 * e2 * e3 + cm2 * (e2 + 2 * e3) * R2) * R3^4
                    )
            ) / (
                2 *
                    e1 *
                    (
                        e2 *
                            (2 * R1^3 + R2^3) *
                            (
                                2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                    cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                    e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                    cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                            ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                    ) +
                    e2 * (
                    2 *
                        e2 *
                        (R1^3 - R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) +
                        cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                )
            )
        coeff[4] =
            -(9 * cm2 * E0 * e1 * e2 * R1^3 * R2^4 * (cm3 * e4 * R3 + 2 * e3 * (e4 + cm3 * R3))) / (
                2 *
                    e1 *
                    (
                        e2 *
                            (2 * R1^3 + R2^3) *
                            (
                                2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                    cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                    e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                    cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                            ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                    ) +
                    e2 * (
                    2 *
                        e2 *
                        (R1^3 - R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) +
                        cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                )
            )



        #coeff[4] = -(9 * cm2 * E0 * e1 * e2 * R1^3 * R2^4 * (cm3 * e4 * R3 + 2 * e3 * (e4 + cm3 * R3))) / den

        #coeff[5] = -(9 * cm2 * E0 * e1 * e2 * R1^3 * R2^4 * R3^3 * (-cm3 * e4 * R3 + e3 * (e4 + cm3 * R3))) / den #
        coeff[5] =
            -(9 * cm2 * E0 * e1 * e2 * R1^3 * R2^4 * R3^3 * (-cm3 * e4 * R3 + e3 * (e4 + cm3 * R3))) / (
                2 *
                    e1 *
                    (
                        e2 *
                            (2 * R1^3 + R2^3) *
                            (
                                2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                    cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                    e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                    cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                            ) + cm2 * e3 * R2 * (R1^3 - R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                    ) +
                    e2 * (
                    2 *
                        e2 *
                        (R1^3 - R2^3) *
                        (
                            2 * e3 * e4 * R2^3 * (e3 + cm2 * R2) +
                                cm3 * (2 * e3 + e4) * R2^3 * (e3 + cm2 * R2) * R3 +
                                e3 * e4 * (-2 * e3 + cm2 * R2) * R3^3 +
                                cm3 * (e3 - e4) * (-2 * e3 + cm2 * R2) * R3^4
                        ) +
                        cm2 * e3 * R2 * (R1^3 + 2 * R2^3) * (2 * e3 * (e4 + cm3 * R3) * (R2^3 - R3^3) + cm3 * e4 * R3 * (R2^3 + 2 * R3^3))
                )
            )

        coeff[6] = -(
            (27 * cm2 * cm3 * E0 * e1 * e2^2 * e3 * R1^3 * R2^4 * R3) / (
                3 *
                    cm3 *
                    e4 *
                    R2^3 *
                    (
                        3 * cm2 * e2 * (2 * e1 + e2) * e3 * R1^3 * R2 +
                            2 * e2 * ((2 * e1 + e2) * R1^3 + (e1 - e2) * R2^3) * (-cm2 * e3 * R2 + e2 * (e3 + cm2 * R2))
                    ) *
                    R3 +
                    2 *
                    (
                        R2^3 * (
                            3 * cm2 * e2 * (2 * e1 + e2) * e3 * R1^3 * R2 +
                                2 * e2 * ((2 * e1 + e2) * R1^3 + (e1 - e2) * R2^3) * (-cm2 * e3 * R2 + e2 * (e3 + cm2 * R2))
                        ) +
                            (
                            -3 * cm2 * e2 * (2 * e1 + e2) * e3 * R1^3 * R2 +
                                e2 * (-2 * e2 * e3 + cm2 * (e2 + 2 * e3) * R2) * ((2 * e1 + e2) * R1^3 + (e1 - e2) * R2^3)
                        ) * R3^3
                    ) *
                    (-cm3 * e4 * R3 + e3 * (e4 + cm3 * R3))
            )
        )



    else
        println("humbug")
    end


end


function scatteredfield2(
    sphere::LayeredSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter()
)
    E0 = excitation.amplitude

    r = norm(point)

    cosθ = dot(excitation.direction, point) / r

    R1 = sphere.radii[2]
    R2 = sphere.radii[1]

    A, B, C, D = scatterCoeff2(sphere, excitation)
    if r >= R1
        ϕ1 = (A / r^2) * cosθ
        return ϕ1
    elseif r >= R2 && r < R1
        ϕ2 = (B * r + C / r^2) * cosθ + E0 * r * cosθ
        return ϕ2
    else
        ϕ3 = D * r * cosθ + E0 * r * cosθ
        return ϕ3
    end
end

function scatterCoeff2(sp::LayeredSphere, ex::UniformField)
    ε1 = ex.embedding.ε
    ε2 = sp.filling[2].ε
    ε3 = sp.filling[1].ε
    R1 = sp.radii[2]
    R2 = sp.radii[1]

    E0 = ex.amplitude

    Nenner = (2 * ε1 + ε2) * (2 * ε2 + ε3) * R1^3 + 2 * (ε1 - ε2) * (ε2 - ε3) * R2^3

    A = -(E0 * (ε1 - ε2) * ((2 * ε2) + ε3) * R1^6 + E0 * (ε1 + 2 * ε2) * (ε2 - ε3) * R1^3 * R2^3) / Nenner

    B = -(3 * E0 * ε1 * (2 * ε2 + ε3) * R1^3) / Nenner

    C = (3 * E0 * ε1 * (-ε2 + ε3) * R1^3 * R2^3) / (Nenner)

    D = -(9 * E0 * ε1 * ε2 * R1^3) / Nenner

    return A, B, C, D

end
"""
    scatteredfield(sphere::DielectricSphere, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field scattered by a Dielectric sphere, for an incident uniform field with polarization in given direction.

The point and the returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::DielectricSphere, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter()
)

    ε0 = excitation.embedding.ε
    ε1 = sphere.filling.ε
    E0 = field(excitation, point, quantity)

    R = sphere.radius
    r = norm(point)

    if r <= R # inside the sphere
        return (3 * ε0 / (ε1 + 2 * ε0) - 1) * E0 # Sihvola&Lindell 1988, gradient of (9) minus the incident part
    end

    ratio = (ε1 - ε0) / (ε1 + 2 * ε0) * R^3

    return E0 * (-ratio / r^3) + 3 * ratio * point / r^5 * dot(E0, point) # Sihvola&Lindell 1988, gradient of (8) minus incident part
end



"""
    scatteredfield(sphere::DielectricSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential scattered by a dielectric sphere, for an incident uniform field with polarization in given direction.

The point and the returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::DielectricSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter()
)

    ε0 = excitation.embedding.ε
    ε1 = sphere.filling.ε
    Φ0 = field(excitation, point, quantity)

    R = sphere.radius
    r = norm(point)

    if r <= R # inside the sphere
        return (3 * ε0 / (ε1 + 2 * ε0) - 1) * Φ0 # Sihvola&Lindell 1988, (9) minus the incident part
    end

    # outside the sphere
    return -Φ0 * ((ε1 - ε0) / (ε1 + 2 * ε0) * R^3 / r^3) # Sihvola&Lindell 1988, (8) minus the incident part
end



"""
    scatteredfield(sphere::DielectricSphereThinImpedanceLayer, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field scattered by a dielectric sphere with a thin coating, where the displacement field in the coating is only in radial direction.
We assume an an incident uniform field with polarization in the given direction.

The point and the returned field are in Cartesian coordinates.
"""

function scatteredfield2(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quaintity::ElectricField;
    parameter::Parameter=Parameter(),
)
    E0 = excitation.amplitude
    R = sphere.radius
    r = norm(point)

    A, B = scatterCoeff2(sphere, excitation)


    # point and excitation.direction are given in cartesian coordinates
    cosθ = dot(excitation.direction, point) / r
    #sinθ = sqrt(1 - cosθ^2)
    sinθ = norm(cross(excitation.direction, point)) / r

    # convert point to Spherical coordinates

    point = cart2sph(point)

    if r < R
        E = SVector(-(E0 + B) * cosθ, (E0 + B) * sinθ, 0.0)
        Erot = rotate(excitation, [E]; inverse=false)[1] # rotate the E Field in relation to the excitation.dircetion
        E_cart = convertSpherical2Cartesian(Erot, point) # convert the E field vector to spherical coorrdinates

        return E_cart

    end
    E = SVector(2 * (A / r^3) * cosθ, (A / r^3) * sinθ, 0.0)
    Erot = rotate(excitation, [E]; inverse=false)[1]
    E_cart = convertSpherical2Cartesian(Erot, point) # convert the E field vector to spherical coorrdinates
    return E_cart
end


function scatteredfield(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::ElectricField;
    parameter::Parameter=Parameter(),
)

    point = rotate(excitation, [point]; inverse=true)[1]
    point_sph = cart2sph(point)

    r = norm(point)

    ẑ = SVector(0.0, 0.0, 1.0) #excitation.direction
    cosθ = dot(ẑ, point) / r
    sinθ = norm(cross(ẑ, point)) / r

    E₀ = excitation.amplitude

    A, K = scatterCoeff(sphere, excitation)

    if r > sphere.radius
        E = -SVector((-2 * A / r^3) * cosθ, (+A / r^3) * (-sinθ), 0.0)
    else
        E = -SVector(((E₀ - K) * cosθ, (-E₀ + K) * sinθ, 0.0))
    end

    E_cart = convertSpherical2Cartesian(E, point_sph)

    return rotate(excitation, [E_cart]; inverse=false)[1]
end



"""
    scatteredfield(sphere::DielectricSphereThinImpedanceLayer, excitation::UniformField, point, quantity::DisplacementField; parameter::Parameter=Parameter())

Compute the displacement field D = ε * E.

The point and the returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::DisplacementField;
    parameter::Parameter=Parameter(),
)

    E = scatteredfield(sphere, excitation, point, ElectricField(quantity.locations); parameter=parameter)

    if norm(point) > sphere.radius
        D = excitation.embedding.ε * E
    else
        D = sphere.filling.ε * E
    end

    return D
end



"""
    scatteredfield(sphere::DielectricSphereThinImpedanceLayer, excitation::UniformField, point, quantity::ScalarPotentialJump; parameter::Parameter=Parameter())

Compute the jump of the scalar potential for a dielectric sphere with a thin coating, where the displacement field in the coating is only in radial direction.
We assume an an incident uniform field with polarization in the given direction.

More precisely, we compute the difference Δ = Φ_i - Φ_e, where Φ_i is the potential on the inner side and ϕ_e the exterior potential.

The point and the returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::ScalarPotentialJump;
    parameter::Parameter=Parameter(),
)

    cosθ = dot(excitation.direction, point) / norm(point)

    ~, K = scatterCoeff(sphere, excitation)

    return sphere.thickness * (sphere.filling.ε / sphere.thinlayer.ε) * K * cosθ

end




"""
    scatteredfield(sphere::DielectricSphereThinImpedanceLayer, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential scattered by a dielectric sphere with a thin coating, where the displacement field in the coating is only in radial direction.
We assume an an incident uniform field with polarization in the given direction.

The point and the returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantity::ScalarPotential;
    parameter::Parameter=Parameter(),
)



    cosθ = dot(excitation.direction, point) / norm(point)

    r = norm(point)



    R = sphere.radius



    E₀ = excitation.amplitude

    A, K = scatterCoeff(sphere, excitation)



    if r >= R

        return (+A / r^2) * cosθ # Jones 1995, (C.1a)

    else
        #println((E₀ - K) * r * cosθ)
        #println((-K) * r * cosθ)
        #return ((E₀ - K) * r * cosθ)
        return ((E₀ - K) * r * cosθ)

    end

end


function scatteredfield2(
    sphere::DielectricSphereThinImpedanceLayer,
    excitation::UniformField,
    point,
    quantify::ScalarPotential;
    parameter::Parameter=Parameter(),
)
    # Definiere Parameter
    # definiere r und R und cos \theta (angle between the direction fo the incident field and the point direction)

    R = sphere.radius

    r = norm(point)

    # point and excitation.direction are in cartesian coordinates
    cosθ = dot(excitation.direction, point) / r


    E0 = excitation.amplitude

    # Definiere die Coeffizienten

    A, B = scatterCoeff2(sphere, excitation)

    if r < R

        #ϕ2 = B * r * cosθ
        ϕ2 = (E0 + B) * r * cosθ

        return ϕ2

    end

    #ϕ1 = -E0 * r * cosθ + (A / r^2) * cosθ

    ϕ1 = (A / r^2) * cosθ

    return ϕ1

end




function scatterCoeff2(sp::DielectricSphereThinImpedanceLayer, ex::UniformField)

    # definition of parameters like in 'Jones'

    # assumption ε_{complex}= ε-j(σ/ω)

    # parameter of the thin layer (cr)

    εm = sp.thinlayer.ε / sp.thickness
    εn = sp.thinlayer.ε
    Δ = sp.thickness

    # dielectric parameter inside the sphere

    ε2 = sp.filling.ε

    # dielectric parameter autside the sphere

    ε1 = ex.embedding.ε

    # Radius of the sphere

    R = sp.radius

    # amplitude of the incident field

    E0 = ex.amplitude

    εx = (εm * R * ε2) / (εm * R + ε2) # effective value

    #A = E0 * R^3 * (εx - ε1) / (εx + 2*ε1)
    A = E0 * R^3 * (R * ε2 * εn - εn * ε1 * R - Δ * ε1 * ε2) / (εn * R * ε2 + 2 * ε1 * εn * R + 2 * ε1 * ε2 * Δ)

    B = -(ε1 / ε2) * ((2 * A) / R^3 + E0)
    B = -E0 * (3 * εn * R * ε1) / (εn * R * ε2 + 2 * ε1 * εn * R + 2 * ε1 * ε2 * Δ)


    return A, B

end


"""
    scatterCoeff(sp::DielectricSphereThinImpedanceLayer, ex::UniformField)

Compute the expansion coefficients for the thin impedance layer case and a uniform static field excitation.
"""



function scatterCoeff(sp::DielectricSphereThinImpedanceLayer, ex::UniformField)

    R = sp.radius

    Δ = sp.thickness

    εₘ = sp.thinlayer.ε

    εₑ = ex.embedding.ε

    εᵢ = sp.filling.ε

    E₀ = ex.amplitude

    A = E₀ * R^3 * (-R * εₑ * εₘ + R * εᵢ * εₘ - Δ * εₑ * εᵢ) / (2 * R * εₑ * εₘ + R * εᵢ * εₘ + 2 * Δ * εₑ * εᵢ)

    K = 3E₀ * R * εₑ * εₘ / (2 * R * εₘ * εₑ + R * εᵢ * εₘ + 2 * Δ * εₑ * εᵢ)



    return A, K

end

"""
    scatteredfield(sphere::PECSphere, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field scattered by a PEC sphere, for an incident uniform field with polarization in the given direction.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(sphere::PECSphere, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

    E0 = field(excitation, point, quantity)

    R = sphere.radius
    r = norm(point)

    T = eltype(point)
    if r <= R
        return -E0
    end

    return R^3 * (-E0 / r^3 + 3 / r^5 * point * dot(E0, point)) # Griffits, Example 3.8
end



"""
    scatteredfield(sphere::PECSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential scattered by a PEC sphere, for an incident uniform field with polarization in the given direction.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::PECSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter()
)

    Φ0 = field(excitation, point, quantity)

    R = sphere.radius
    r = norm(point)

    T = eltype(point)
    if r <= R
        return -Φ0
    end

    return Φ0 * (-R^3 / r^3) # Griffits, Example 3.8
end



"""
    scatteredfield(sphere::LayeredSphere, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field scattered by a layered dielectric sphere, for an incident uniform field with polarization in the given direction
using `Sihvola and Lindell, 1988, Transmission line analogy for calculating the effective permittivity of mixtures with spherical multilayer scatterers`.

In contrast to `Sihvola and Lindell` the radii of the shells are ordered from inside to outside as depicted in the documentation.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::LayeredSphere{LN,LR,LC},
    excitation::UniformField{FC,FT,FR},
    point,
    quantity::ElectricField;
    parameter::Parameter=Parameter(),
) where {LN,LR,LC,FC,FT,FR}

    E0 = excitation.amplitude
    dir = excitation.direction
    r = norm(point)

    C, D = scatterCoeff(sphere, excitation, r)

    return E0 * (C * dir - D * dir / r^3 + 3 * D * point * dot(dir, point) / r^5 - dir)
end



"""
    scatteredfield(sphere::LayeredSphere, excitation::UniformField, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential scattered by a layered dielectric sphere, for an incident uniform field with polarization in the given direction
using `Sihvola and Lindell, 1988, Transmission line analogy for calculating the effective permittivity of mixtures with spherical multilayer scatterers`.

In contrast to `Sihvola and Lindell` the radii of the shells are ordered from inside to outside as depicted in the documentation.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::LayeredSphere{LN,LR,LC},
    excitation::UniformField{FC,FT,FR},
    point,
    quantity::ScalarPotential;
    parameter::Parameter=Parameter(),
) where {LN,LR,LC,FC,FT,FR}

    Φ0 = field(excitation, point, quantity)
    r = norm(point)

    C, D = scatterCoeff(sphere, excitation, r)

    return (C - D / r^3 - 1.0) * Φ0
end



"""
    scatterCoeff(sphere::LayeredSphere{LN,LR,LC}, excitation::UniformField{FC,FT,FR}, r) where {LN,LR,LC,FC,FT,FR}

Scatter coefficients according to `Sihvola and Lindell`.
However, the radii of the shells are ordered from inside to outside as depicted in the documentation.
"""
function scatterCoeff(sphere::LayeredSphere{LN,LR,LC}, excitation::UniformField{FC,FT,FR}, r) where {LN,LR,LC,FC,FT,FR}

    a = reverse(sphere.radii)
    n = length(a)
    #@show a
    perms = reverse(getfield.(vcat(sphere.filling, excitation.embedding), 1))
    #@show perms
    T = promote_type(LR, LC, FC, FT, FR)

    Bk = zeros(SMatrix{2,2,T}, n)
    B = Matrix(I, 2, 2)

    for k in range(n; stop=1, step=-1)

        B11 = perms[k+1] + 2 * perms[k]
        B12 = 2 * (perms[k+1] - perms[k]) * a[k]^-3
        B21 = (perms[k+1] - perms[k]) * a[k]^3
        B22 = 2 * perms[k+1] + perms[k]

        Bk[k] = 1 / (3 * perms[k]) * ([B11 B12; B21 B22])
        B = Bk[k] * B
    end

    Ck = zeros(T, n + 1)
    Dk = zeros(T, n + 1)

    Ck[1] = 1
    Dk[n+1] = 0
    Dk[1] = B[2, 1] / B[1, 1]
    Ck[n+1] = 1 / B[1, 1]

    for k in range(n; stop=2, step=-1)

        Ck[k], Dk[k] = Bk[k] * [Ck[k+1], Dk[k+1]]
    end

    # find out in what layer `point` is
    pos = 0

    for k in 1:n
        r < a[k] && (pos = k)
    end

    C = Ck[pos+1]
    D = Dk[pos+1]

    return C, D
end



"""
    scatteredfield(sphere::LayeredSpherePEC, excitation::UniformField{FC,FT,FR}, point, quantity::ScalarPotential; parameter::Parameter=Parameter())

Compute the scalar potential scattered by a layered dielectric sphere with PEC core, for an incident uniform field with polarization in the given direction
using `Sihvola and Lindell, 1988, Transmission line analogy for calculating the effective permittivity of mixtures with spherical multilayer scatterers`

In contrast to `Sihvola and Lindell` the radii of the shells are ordered from inside to outside as depicted in the documentation.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::LayeredSpherePEC{LN,LD,LR,LC},
    excitation::UniformField{FC,FT,FR},
    point,
    quantity::ScalarPotential;
    parameter::Parameter=Parameter(),
) where {LN,LD,LR,LC,FC,FT,FR}

    Φ0 = field(excitation, point, quantity)
    r = norm(point)

    C, D = scatterCoeff(sphere, excitation, r)

    return Φ0 * (C - D / r^3) - Φ0
end


"""
    scatteredfield(sphere::LayeredSpherePEC, excitation::UniformField, point, quantity::ElectricField; parameter::Parameter=Parameter())

Compute the electric field scattered by a layered dielectric sphere with PEC core, for an incident uniform field with polarization in the given direction
using `Sihvola and Lindell, 1988, Transmission line analogy for calculating the effective permittivity of mixtures with spherical multilayer scatterers`.

In contrast to `Sihvola and Lindell` the radii of the shells are ordered from inside to outside as depicted in the documentation.

The point and returned field are in Cartesian coordinates.
"""
function scatteredfield(
    sphere::LayeredSpherePEC{LN,LD,LR,LC},
    excitation::UniformField{FC,FT,FR},
    point,
    quantity::ElectricField;
    parameter::Parameter=Parameter(),
) where {LN,LD,LR,LC,FC,FT,FR}

    E0 = excitation.amplitude
    r = norm(point)
    dir = excitation.direction

    C, D = scatterCoeff(sphere, excitation, r)

    return E0 * (C * dir - D * dir / r^3 + 3 * D * point * dot(dir, point) / r^5 - dir)
end



"""
    scatterCoeff(sphere::LayeredSpherePEC{LN,LD,LR,LC}, excitation::UniformField{FC,FT,FR}, r) where {LN,LD,LR,LC,FC,FT,FR}

Scatter coefficients according to `Sihvola and Lindell`.
However, the radii of the shells are ordered from inside to outside as depicted in the documentation.
"""
function scatterCoeff(sphere::LayeredSpherePEC{LN,LD,LR,LC}, excitation::UniformField{FC,FT,FR}, r) where {LN,LD,LR,LC,FC,FT,FR}

    a = reverse(sphere.radii)

    n = length(a) - 1
    perms = reverse(getfield.(vcat(sphere.filling, excitation.embedding), 1))
    @show perms
    T = promote_type(LR, LC, FC, FT, FR)

    Bk = zeros(SMatrix{2,2,T}, n)
    B = Matrix(I, 2, 2)

    for k in range(n; stop=1, step=-1)
        B11 = perms[k+1] + 2 * perms[k]
        B12 = 2 * (perms[k+1] - perms[k]) * a[k]^-3
        B21 = (perms[k+1] - perms[k]) * a[k]^3
        B22 = 2 * perms[k+1] + perms[k]

        Bk[k] = 1 / (3 * perms[k]) * ([B11 B12; B21 B22])
        B = Bk[k] * B
    end
    Ck = zeros(T, n + 1)
    Dk = zeros(T, n + 1)

    Ck[1] = 1
    Dk[1] = (B[2, 1] + B[2, 2] * a[end]^3) / (B[1, 1] + B[1, 2] * a[end]^3)
    Ck[n+1] = 1 / (B[1, 1] + B[1, 2] * a[end]^3)
    Dk[n+1] = a[end]^3 * Ck[n+1]

    for k in range(n; stop=2, step=-1)

        Ck[k], Dk[k] = Bk[k] * [Ck[k+1], Dk[k+1]]
    end

    # find out in what layer `point` is
    pos = 0
    for k in 1:(n+1)
        r < a[k] && (pos = k)
    end

    if pos == n + 1
        C = 0
        D = 0
    else
        C = Ck[pos+1]
        D = Dk[pos+1]
    end

    return C, D
end



fieldType(F::ElectricField) = SVector{3,Complex{eltype(F.locations[1])}}
fieldType(F::DisplacementField) = SVector{3,Complex{eltype(F.locations[1])}}
fieldType(F::ScalarPotential) = Complex{eltype(F.locations[1])}
fieldType(F::ScalarPotentialJump) = Complex{eltype(F.locations[1])}
