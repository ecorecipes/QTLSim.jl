using Aqua
using QTLSim
using Test

@testset "Aqua" begin
    # `QTLSim.effective_size === EcologicalInterfaces.effective_size` preserves the
    # legacy `(N::Real, nsurv::Real; scheme)` method for backwards compatibility;
    # all new effective_size methods dispatch on QTLSim-owned types.
    Aqua.test_all(QTLSim; piracies = (; treat_as_own = [QTLSim.effective_size]))
end
