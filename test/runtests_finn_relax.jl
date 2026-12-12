using FUSE
using Test
import FUSE.TurbulentTransport

@testset "ActorFINN.relax" begin
    finn_model = "finn_sat3_d3d_withnegD"
    # the model file is a large file of TurbulentTransport: not every installation has its content
    available = try
        TurbulentTransport.load_finn_model_once(finn_model)
        true
    catch
        false
    end
    if !available
        @info "ActorFINN.relax: FINN model not available, test skipped"
    else
        ini, act = FUSE.case_parameters(:ITER; init_from=:scalars)
        dd = IMAS.dd()
        FUSE.init(dd, ini, act)
        act.ActorFINN.finn_model = finn_model
        rho_transport = act.ActorFINN.rho_transport
        function profiles(relax)
            dd1 = deepcopy(dd)
            FUSE.ActorFINN(dd1, act; relax)
            cp1d = dd1.core_profiles.profiles_1d[]
            return (rho=cp1d.grid.rho_tor_norm, Te=cp1d.electrons.temperature, Ti=cp1d.t_i_average, ne=cp1d.electrons.density_thermal)
        end
        old = let cp1d = dd.core_profiles.profiles_1d[]
            (Te=cp1d.electrons.temperature, Ti=cp1d.t_i_average, ne=cp1d.electrons.density_thermal)
        end
        full = profiles(1.0)
        half = profiles(0.5)
        edge = findall(>=(rho_transport[end]), full.rho)[2:end]
        for q in (:Te, :Ti, :ne)
            f, h, o = getproperty(full, q), getproperty(half, q), getproperty(old, q)
            # the relaxed profile lies between the present one and the predicted one, and differs from both
            @test min(o[1], f[1]) < h[1] < max(o[1], f[1])
            # the logarithmic gradient on the transport grid is the mean of the two
            k = [IMAS.argmin_abs(full.rho, x) for x in rho_transport]
            z(p) = IMAS.calc_z(full.rho, p, :backward)[k]
            @test isapprox(z(h), 0.5 .* z(f) .+ 0.5 .* z(o); rtol=0.05, atol=0.05)
            # outside the transport grid nothing changes
            @test isapprox(h[edge], o[edge]; rtol=1e-8) && isapprox(f[edge], o[edge]; rtol=1e-8)
        end
        @test_throws Exception FUSE.ActorFINN(deepcopy(dd), act; relax=0.0)
    end
end
