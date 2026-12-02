using JET
using QTLSim
using Test

@testset "JET static analysis" begin
    JET.test_package(QTLSim; target_modules = (QTLSim,), toplevel_logger = nothing)
end
