using IllustrisReader
using Test
using Aqua
using ExplicitImports
using JET

@testset "IllustrisReader.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(IllustrisReader)
        @test check_no_stale_explicit_imports(IllustrisReader) === nothing
        @test check_no_self_qualified_accesses(IllustrisReader) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(IllustrisReader; target_modules=(IllustrisReader,))
        end
    end

    # Write your tests here.
end
