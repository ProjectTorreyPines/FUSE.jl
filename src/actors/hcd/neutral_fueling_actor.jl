#= ============== =#
#  NEUTRAL FUELING  #
#= ============== =#
@actor_parameters_struct ActorNeutralFueling{T} begin
    τp_over_τe::Entry{Float64} = Entry{Float64}("-", "Particle confinement time as fraction of energy confinement time"; default=0.5)
    T_wall::Entry{Float64} = Entry{Float64}("eV", "Wall temperature"; default=10.0)
    ngrid::Entry{Int} = Entry{Int}("-", "Number of points of the NEUCG radial grid (clustered toward the edge)"; default=61)
    ntheta::Entry{Int} = Entry{Int}("-", "Number of points of the NEUCG angular quadrature"; default=10)
end

mutable struct ActorNeutralFueling{D,P} <: SingleAbstractActor{D,P}
    dd::IMAS.DD{D}
    par::OverrideParameters{P,FUSEparameters__ActorNeutralFueling{P}}
    function ActorNeutralFueling(dd::IMAS.DD{D}, par::FUSEparameters__ActorNeutralFueling{P}; kw...) where {D<:Real,P<:Real}
        logging_actor_init(ActorNeutralFueling)
        par = OverrideParameters(par; kw...)
        return new{D,P}(dd, par)
    end
end

"""
    ActorNeutralFueling(dd::IMAS.DD, act::ParametersAllActors; kw...)

Calculates the particle source from wall recycling with the NEUCG neutral transport model
(K. H. Burrell, Journal of Computational Physics 27.1, 1978: 88-102), as implemented in ONETWO (neucg2).

The plasma is treated as an infinite cylinder of radius `rho_tor[end]`. Neutrals enter from the wall as a
Maxwellian at the wall temperature, are ionized by electrons and charge-exchange with the hydrogenic ions
(rate coefficients from Freeman & Jones, 1974, assumed independent of the neutral velocity); charge-exchange
neutrals are born with the local ion Maxwellian. The resulting integral equation for the neutral density
is solved on a radial grid clustered toward the edge, with the logarithmic singularity of the kernel treated
with the Krylov–Paltsev quadrature.

The total ionization source is normalized so that it balances the loss of the hydrogenic ions,
`∫ n_H dV / τp`, with `τp = τp_over_τe × τe`.

!!! note

    Reads data from `dd.equilibrium`, `dd.core_profiles` and stores results in
    `dd.core_profiles.profiles_1d.neutral` and `dd.core_sources`
"""
function ActorNeutralFueling(dd::IMAS.DD, act::ParametersAllActors; kw...)
    actor = ActorNeutralFueling(dd, act.ActorNeutralFueling; kw...)
    step(actor)
    finalize(actor)
    return actor
end

function _step(actor::ActorNeutralFueling)
    dd = actor.dd
    par = actor.par

    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]

    hydrogenic_ion_list = [ion for ion in cp1d.ion if IMAS.is_hydrogenic(ion) && !ismissing(ion, :density_thermal) && sum(ion.density_thermal) > 0.0]
    if isempty(hydrogenic_ion_list)
        return actor
    end

    τp = min(10.0, par.τp_over_τe * IMAS.tau_e_thermal(dd; include_radiation=true, include_time_derivative=false))

    Sneut, nneut = neucg(eqt, cp1d, hydrogenic_ion_list, τp, par.T_wall; ngrid=par.ngrid, ntheta=par.ntheta)

    neut = resize!(cp1d.neutral, "ion_index" => 1)
    neut.density = nneut

    source = resize!(dd.core_sources.source, :gas_puff, "identifier.name" => "gas"; wipe=false)
    IMAS.new_source(source, source.identifier.index, "gas", cp1d.grid.rho_tor_norm, cp1d.grid.volume, cp1d.grid.area; electrons_particles=Sneut)

    # ion particle source from the wall, in proportion to the hydrogenic ion inventories
    inventories = [trapz(cp1d.grid.volume, ion.density_thermal) for ion in hydrogenic_ion_list]
    fractions = inventories ./ sum(inventories)
    cs1d = source.profiles_1d[]
    resize!(cs1d.ion, length(hydrogenic_ion_list))
    for (cs1d_ion, ion, fraction) in zip(cs1d.ion, hydrogenic_ion_list, fractions)
        cs1d_ion.label = ion.label
        fill!(cs1d_ion.element, ion.element)
        cs1d_ion.particles = cs1d.electrons.particles .* fraction
        cs1d_ion.particles_inside = cs1d.electrons.particles_inside .* fraction
    end

    return actor
end

# ================ #
#  NEUCG functions #
# ================ #

# Rational fits of Gₙ(x) = 2/√π ∫₀^∞ dη ηⁿ exp(-η² - x/η) (Eq. 12 in Burrell), from ONETWO; max relative error ~2e-4
g0f1(x) = (9.9995058e-1 + x * (7.7628443e+2 + x * (-4.3649686e+3 + x * 6.1480022e+4))) /
          (1.0 + x * 7.8621464e+2)
g0f2(x) = (9.9703418e-1 + x * (7.7783588e+1 + x * (3.9012546e+2 + x * (-8.9205431e+2 + x * 1.0037943e+3)))) /
          (1.0 + x * (8.4398466e+1 + x * 7.1649574e+2))
g0f3(x) = (9.7552510e-1 + x * (7.0647154 + x * (-4.0953920 + x * (9.0556774e-1 - x * 5.8788928e-2)))) /
          (1.0 + x * (1.1344206e+1 + x * 1.5956867e+1))
g0f4(x) = (8.4513992e-1 + x * (-2.2811875e-1 + x * (2.5926818e-2 + x * (-1.4549910e-3 + x * 3.3570582e-5)))) /
          (1.0 + x * (2.0520190 + x * (6.1145865e-1 + x * 1.2572764e-1)))
g0f5(x) = (1.9937501e-3 + x * (-3.2073160e-4 + x * (1.7925104e-5 - x * 3.4571807e-7))) /
          (1.0 + x * (-3.3316230e-1 + x * 3.6461690e-2))
g0f6(x) = (-2.4903487e-7 + x * 7.3163546e-9) /
          (1.0 + x * (-3.2915104e-1 + x * (4.3949080e-2 + x * (-2.9908526e-3 + x * (1.0457349e-4 - x * 1.5316628e-6)))))

"""
    g0(x::Real)

G₀(x) (Eq. 12 in Burrell), rational fits from ONETWO
"""
function g0(x::Real)
    if x > 23.0
        return zero(x)
    elseif x > 15.0
        return g0f6(x)
    elseif x > 8.0
        return g0f5(x)
    elseif x > 1.0
        return g0f4(x)
    elseif x > 0.1
        return g0f3(x)
    elseif x > 0.01
        return g0f2(x)
    else
        return g0f1(x)
    end
end

g1f1(x) = (5.6418256e-1 + x * (7.6987602 + x * (1.7382026e-1 + x * (-3.7205545 + x * (2.3330170 - x * 5.5200657e-1))))) /
          (1.0 + x * (1.5405905e+1 + x * 2.2881654e+1))
g1f2(x) = (5.4679544e-1 + x * (-1.3486195e-1 + x * (1.3867652e-2 + x * (-6.9690004e-4 + x * 1.4249435e-5)))) /
          (1.0 + x * (1.2227160 + x * (2.9519202e-1 + x * 5.2677797e-2)))
g1f3(x) = (-2.8658332e-3 + x * (2.1641101e-4 - x * 4.3331406e-6)) /
          (1.0 + x * (-6.7002968e-1 + x * (1.7850153e-1 + x * (-2.6814973e-2 + x * (1.9753437e-3 - x * 8.6337343e-5)))))
g1f4(x) = (5.2280034e-7 - x * 1.3739458e-8) /
          (1.0 + x * (-3.8248068e-1 + x * (6.1669795e-2 + x * (-5.3850087e-3 + x * (2.7014959e-4 + x * (-7.4475777e-6 + x * 9.0283061e-8))))))

"""
    g1(x::Real)

G₁(x) (Eq. 12 in Burrell), rational fits from ONETWO
"""
function g1(x::Real)
    if x > 23.0
        return zero(x)
    elseif x > 15.0
        return g1f4(x)
    elseif x > 8.0
        return g1f3(x)
    elseif x > 1.0
        return g1f2(x)
    else
        return g1f1(x)
    end
end

"""
    cxr(x::Real)

This function calculates the charge exchange rate for hydrogen atoms interacting with protons in units of cm**3/s.
x is in units of keV for 1.0e-3 .le. x .le. 100, the the formula is taken from the paper by r.l. freeman and e.m. jones
clm-r 137 culham laboratory 1974 for x.lt.1.0e-3, a rate coefficient derived from an analytic average
over the approximate cross section, sigma=0.6937e-14*(1.0-0.155*LOG10 (e/1ev))**2 is used.  this cross section is
an approximation to that given by Riviere, Nuclear Fusion 11,363(1971).
"""
function cxr(x::Real)
    tc = log(x) + 6.9077553
    dum = 0.2530205e-4 - tc * 0.8230751e-6
    tc = -0.1841757e2 + tc * (0.528295 - tc * (0.2200477 - tc * (0.9750192e-1 - tc *
                                                                                (0.1749183e-1 - tc * (0.4954298e-3 +
                                                                                                      tc * (0.2174910e-3 - tc * dum))))))
    return exp(tc)
end

"""
    eir(x::Real)

This function calculates the ionization rate of atomic hydrogen by ele
impact in units of cm**3/s.  x is in units of keV
the formula is taken from the paper by r.l. freeman and e.m. jones
clm-r 137 culham laboratory 1974
"""
function eir(x::Real)
    ta = log(x) + 6.9077553
    ta = (-0.3173850e2 +
          ta * (0.1143818e2 - ta * (0.3833998e1 - ta * (0.7046692 - ta
                                                                    *
                                                                    (0.7431486e-1 - ta * (0.4153749e-2 - ta * 0.9486967e-4))))))
    return exp(ta)
end

# Krylov–Paltsev 10-point rule for ∫₀¹ [p(x) + q(x) ln x] dx (ONETWO kgrid)
const NEUCG_KP_X = (0.101394196e-1, 0.592766049e-1, 0.147205025, 0.266893349, 0.408097323,
    0.558341000, 0.704006629, 0.831548182, 0.928781769, 0.986191429)
const NEUCG_KP_W = (0.284355910e-1, 0.693868683e-1, 0.105280045, 0.132373448, 0.147936959,
    0.150260429, 0.138791499, 0.114239061, 0.786206825e-1, 0.352595508e-1)

"""
    neucg_theta_quadrature(nt::Int)

Quadrature over θ ∈ [0, π/2]: Gauss–Legendre in v with θ = log(c₁v + c₂), which moves the points toward π/2,
where the kernel peaks (ONETWO nugrid). Returns sin(θ) and the weights.
"""
function neucg_theta_quadrature(nt::Int)
    c1 = (exp(π / 2) - 1) / 2
    c2 = c1 + 1
    v, w = QuadGK.gauss(nt)
    sint = @. sin(log(c1 * v + c2))
    wt = @. w * c1 / (c1 * v + c2)
    return sint, wt
end

"""
    neucg_At!(out::AbstractVector, rs, r0::Real, ra::AbstractVector, a1::AbstractVector)

A_T (Eq. 11 in Burrell): integral of the loss rate `a1` (given on the grid `ra`, linearly interpolated) along the
chord with impact parameter `r0`, from the tangency point out to each of the radii `rs` (sorted, all ≥ r0).
Trapezoidal rule in the chord coordinate x = √(r² - r0²), with base points at the grid points crossed (ONETWO atv1).
"""
function neucg_At!(out::AbstractVector, rs, r0::Real, ra::AbstractVector, a1::AbstractVector)
    nra = length(ra)
    af(i, r) = a1[i] + (a1[i+1] - a1[i]) * (r - ra[i]) / (ra[i+1] - ra[i])
    function xf(r)
        d = r^2 - r0^2
        # the chord length vanishes at the tangency radius, where the derivative of sqrt is infinite
        return d <= 0 ? zero(d) : sqrt(d)
    end
    i = clamp(searchsortedlast(ra, r0), 1, nra - 1)
    a11 = af(i, r0)
    x1 = zero(xf(r0))
    acc = zero(a11 * x1)
    for (j, rj) in enumerate(rs)
        while i < nra - 1 && rj > ra[i+1]
            i += 1
            a12 = a1[i]
            x2 = xf(ra[i])
            acc += (a11 + a12) * (x2 - x1)
            a11, x1 = a12, x2
        end
        a12 = af(i, rj)
        x2 = xf(rj)
        acc += (a11 + a12) * (x2 - x1)
        a11, x1 = a12, x2
        out[j] = 0.5 * acc
    end
    return out
end

"""
    neucg_solve(r, ne, nH, Te, Ti, mi, Twall; ntheta=10, ratef=1.0)

Solves the NEUCG integral equation (Eq. 7 in Burrell) for one neutral species with a wall source and no reflection.

Inputs on the grid `r` [cm] (with `r[1] == 0` and `r[end]` the plasma radius): electron and hydrogenic ion densities
[cm⁻³], temperatures [keV], ion mass [amu], wall temperature [keV]. `ratef` multiplies all the rate coefficients
(ONETWO correction for elongated plasmas).

Returns the neutral density on `r`, for a wall source of arbitrary normalization.
"""
function neucg_solve(r::AbstractVector, ne::AbstractVector, nH::AbstractVector, Te::AbstractVector, Ti::AbstractVector,
    mi::Real, Twall::Real; ntheta::Int=10, ratef::Real=1.0)

    nr = length(r)
    @assert r[1] == 0 "NEUCG grid must start at r=0"
    cmskev = 100.0 * sqrt(2.0 * 1e3 * IMAS.mks.e / IMAS.mks.m_p) # thermal velocity [cm/s] = cmskev * sqrt(T[keV] / m[amu])

    cxrate = @. ratef * cxr(Ti / mi)
    a1 = @. ratef * ne * eir(Te) + nH * cxrate # neutral loss rate A [1/s]
    b1 = @. nH * cxrate # charge-exchange birth rate per neutral B [1/s]
    vth = @. cmskev * sqrt(Ti / mi)
    vthw = cmskev * sqrt(Twall / mi)
    b1v = @. b1 / (sqrt(π) * vth)

    T = promote_type(eltype(r), eltype(a1), eltype(vth), typeof(vthw))

    # trapezoidal weights of the radial quadrature, times ρ
    wr = zeros(eltype(r), nr)
    for i in 1:nr-1
        wr[i] += (r[i+1] - r[i]) / 2
        wr[i+1] += (r[i+1] - r[i]) / 2
    end
    rwr = r .* wr

    sint, wt = neucg_theta_quadrature(ntheta)

    # atrr[j, i, k]: A_T out to r[j] along the chord with impact parameter r[i] * sint[k], for j ≥ i
    atrr = zeros(T, nr, nr, ntheta)
    for i in 1:nr, k in 1:ntheta
        @views neucg_At!(atrr[i:nr, i, k], view(r, i:nr), r[i] * sint[k], r, a1)
    end

    # θ integral of the kernel (Eq. 9, without the factor ρ B(ρ)/(√π vth(ρ))): k11[j, i] for source ρ = r[j]
    # and field point r = r[i], with vth of the source point (ONETWO kernel)
    k11 = zeros(T, nr, nr)
    for i in 1:nr-1, j in i+1:nr
        if i == 1
            # ρ< = 0: no dependence on θ
            apm = atrr[j, 1, 1]
            k11[j, 1] = π * g0(apm / vth[j]) / r[j]
            k11[1, j] = π * g0(apm / vth[1]) / r[j]
        else
            sum1p = zero(T)
            sum1r = zero(T)
            for k in 1:ntheta
                r0 = r[i] * sint[k]
                wtx = wt[k] / sqrt(r[j]^2 - r0^2)
                ap = atrr[j, i, k] + atrr[i, i, k]
                am = atrr[j, i, k] - atrr[i, i, k]
                sum1p += wtx * (g0(ap / vth[j]) + g0(am / vth[j]))
                sum1r += wtx * (g0(ap / vth[i]) + g0(am / vth[i]))
            end
            k11[j, i] = sum1p
            k11[i, j] = sum1r
        end
    end

    # The kernel has a logarithmic singularity at ρ = r. As in Eqs. 17-18, n(r) ∫ρ K(r, ρ) dρ is added and
    # subtracted; the integral is done with the Krylov–Paltsev quadrature and the diagonal gets what the
    # trapezoidal sum misses of it (ONETWO kintegral)
    buf = zeros(T, 2)
    function theta_integral(plt, pgt, ir)
        s = zero(T)
        for k in 1:ntheta
            r0 = plt * sint[k]
            neucg_At!(buf, (plt, pgt), r0, r, a1)
            s += wt[k] / sqrt(pgt^2 - r0^2) * (g0((buf[2] + buf[1]) / vth[ir]) + g0((buf[2] - buf[1]) / vth[ir]))
        end
        return s
    end
    k11[1, 1] = wr[1] * π
    for i in 2:nr
        rr = r[i]
        ki = zero(T)
        for (x, w) in zip(NEUCG_KP_X, NEUCG_KP_W)
            rk = rr * (1 - x)
            ki += rr * w * rk * theta_integral(rk, rr, i)
        end
        if i < nr
            amr = r[nr] - rr
            for (x, w) in zip(NEUCG_KP_X, NEUCG_KP_W)
                rk = rr + amr * x
                ki += amr * w * rk * theta_integral(rr, rk, i)
            end
        end
        offdiag = zero(T)
        for j in 1:nr
            j != i && (offdiag += rwr[j] * k11[i, j])
        end
        k11[i, i] = ki - offdiag
    end

    # complete the kernel with the factors ρ w(ρ) B(ρ)/(√π vth(ρ)) (the diagonal gets B/(√π vth) only)
    for i in 1:nr, j in 1:nr
        k11[j, i] *= b1v[j] * (j == i ? 1.0 : rwr[j])
    end

    # density of neutrals coming from the wall without collisions (Eq. 8), with an arbitrary normalization
    h = zeros(T, nr)
    for i in 1:nr, k in 1:ntheta
        atr = atrr[i, i, k]
        ata = atrr[nr, i, k]
        h[i] += wt[k] * (g1((ata + atr) / vthw) + g1((ata - atr) / vthw))
    end

    # n(rᵢ) (1 - Kᵢᵢ) = h(rᵢ) + Σ_{j≠i} K(rⱼ, rᵢ) n(rⱼ)
    return (LinearAlgebra.I - transpose(k11)) \ h
end

function neucg_interp(x::AbstractVector, y::AbstractVector, xi::Real)
    i = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
    t = (xi - x[i]) / (x[i+1] - x[i])
    return y[i] + t * (y[i+1] - y[i])
end

"""
    neucg(eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d, hydrogenic_ion_list::AbstractVector, τp::Real, T_wall::Real; ngrid::Int=61, ntheta::Int=10)

Neutral density [m⁻³] and ionization source [m⁻³/s] on the `cp1d` grid from the NEUCG model
(K. H. Burrell, Journal of Computational Physics 27.1, 1978: 88-102), normalized so that the ionization
balances the loss of the hydrogenic ions `∫ n_H dV / τp`
"""
function neucg(
    eqt::IMAS.equilibrium__time_slice,
    cp1d::IMAS.core_profiles__profiles_1d,
    hydrogenic_ion_list::AbstractVector,
    τp::Real,
    T_wall::Real;
    ngrid::Int=61,
    ntheta::Int=10)

    rho = cp1d.grid.rho_tor_norm
    volume = cp1d.grid.volume

    nH = sum(ion.density_thermal for ion in hydrogenic_ion_list)
    mi = trapz(volume, sum(ion.density_thermal .* ion.element[1].a for ion in hydrogenic_ion_list)) / trapz(volume, nH)
    ne = cp1d.electrons.density
    Te = cp1d.electrons.temperature
    Ti = cp1d.t_i_average

    # plasma radius seen by the neutrals: rho_tor at the boundary; ONETWO corrects the rates for elongation with
    # the ratio of √κ a to it
    kappa = eqt.profiles_1d.elongation[end]
    amin = 0.5 * (eqt.profiles_1d.r_outboard[end] - eqt.profiles_1d.r_inboard[end])
    rhoa = eqt.profiles_1d.rho_tor[end]
    ratef = sqrt(kappa) * amin / rhoa

    # grid clustered toward the edge, where the neutral density varies on the shortest scale
    x = sin.(range(0.0, π / 2, ngrid))
    x[1] = 0.0
    x[end] = 1.0
    r = x .* (rhoa * 100.0) # cm
    on_grid(y) = [neucg_interp(rho, y, xi) for xi in x]

    nn = neucg_solve(r, on_grid(ne) ./ 1e6, on_grid(nH) ./ 1e6, on_grid(Te) ./ 1e3, on_grid(Ti) ./ 1e3, mi, T_wall / 1e3; ntheta, ratef)

    # back to the cp1d grid, interpolating the logarithm of the density, which varies exponentially near the edge
    if all(>(0.0), nn)
        lognn = log.(nn)
        nneut = [exp(neucg_interp(x, lognn, rhoi)) for rhoi in rho]
    else
        nneut = [neucg_interp(x, nn, rhoi) for rhoi in rho]
    end

    sion = @. nneut * ne * eir(Te / 1e3) * ratef * 1e-6
    correction = (trapz(volume, nH) / τp) / trapz(volume, sion)
    return sion .* correction, nneut .* correction
end
