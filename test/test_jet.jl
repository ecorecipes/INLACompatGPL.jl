using JET
using INLACompatGPL
using Test

@testset "JET static analysis" begin
    JET.test_package(
        INLACompatGPL;
        target_modules = (INLACompatGPL,),
        toplevel_logger = nothing,
    )
end
