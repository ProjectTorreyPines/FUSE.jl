using FUSE
using Test

@testset "time_basis_average! with equal channel records" begin
    # IDSs compare by content, so channels whose position records are equal must still each get the new time base.
    # With a content-keyed dictionary about 1 % of equal records kept the old one, hence the many channels.
    dd = IMAS.dd()
    time = collect(range(0.0, 1.0, 11))
    nch = 3000
    for k in 1:nch
        ch = resize!(dd.charge_exchange.channel, k)[k]
        ch.position.r.time = copy(time)
        ch.position.r.data = fill(1.0 + 1e-4 * k, length(time))
        ch.position.z.time = copy(time)
        ch.position.z.data = fill(0.015, length(time))
    end
    time_basis = [0.25, 0.5, 0.75]
    FUSE.time_basis_average!(dd.charge_exchange, time_basis, 0.1)
    @test count(ch -> ch.position.r.time == time_basis && length(ch.position.r.data) == 3, dd.charge_exchange.channel) == nch
    @test count(ch -> ch.position.z.time == time_basis && length(ch.position.z.data) == 3, dd.charge_exchange.channel) == nch
end
