    R = 1

    Δ = 2

    εₘ = 3

    εₑ = 4

    εᵢ = 5

    E₀ = 6

    A = E₀ * R^3 * (-R * εₑ * εₘ + R * εᵢ * εₘ - Δ * εₑ * εᵢ) / (2R * εₑ * εₘ + R * εᵢ * εₘ + 2Δ * εₑ * εᵢ)



    εm = 3 /2

    # dielectric parameter inside the sphere

    ε2 = 5

    # dielectric parameter autside the sphere

    ε1 = 4
ε3=9
    # Radius of the sphere

    R1 = 1
    R2 = 3
    # amplitude of the incident field

    E0 = 6
    cm1 = 10
    cm2 =11
    εx = (εm * R * ε2) / (εm * R + ε2) # effective value

    A2 = E0 * R^3 * (εx - ε1) / (εx + 2*ε1)

    Nenner = 2 *ε2 * ε3* R1^3 *(cm1* ε2 * R1+2* ε1* (ε2 +cm1* R1))+
    cm2 *(2* ε2 +ε3)* R1^3* (cm1 *ε2 * R1+2 * ε1 *(ε2+cm1 *R1))* R2
    -2* ε2 *ε3 *(2 *ε1* ε2-cm1* ε1* R1+cm1* ε2* R1)* R2^3
    -2* cm2* (ε2-ε3)* (2* ε1 *ε2-cm1* ε1* R1+cm1 *ε2* R1)* R2^4

    a= (E0*R1^3*(2* ε2 *ε3 *R1^3 *(-ε1 * ε2+cm1 *(-1+ε2) *R1)+cm2 *(2* ε2+ε3)* R1^3* (-ε1 * ε2+cm1 *(-1+ε2)* R1)* R2+ε2* ε3* (2* ε1 * ε2-cm1* (1+2* ε2)* R1)* R2^3+cm2 *(ε2-ε3) *(2* ε1* ε2-cm1 *(1+2* ε2)* R1)* R2^4))/Nenner