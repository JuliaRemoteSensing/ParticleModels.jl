@testset "optical refractive index table loaders" begin
    # Warren-Brandt-style whitespace table (wavelength in μm, n, k)
    wb_str = """
    # Warren & Brandt (2008) ice sample
    0.500   1.3130   1.84e-9
    1.000   1.3015   1.95e-6
    3.000   1.3710   2.72e-1 # strong OH stretch absorption band
    """
    tab = parse_refractive_index_table(wb_str; format=:whitespace, x_unit=:um)
    @test tab isa TabulatedPermittivity
    f_3um = 299792458.0 / 3.0e-6
    @test epsilon(tab, f_3um, 266.0) ≈ ComplexF64(1.3710, 0.272)^2
    @test imag(epsilon(tab, f_3um, 266.0)) > 0.0

    # refractiveindex.info CSV format with header
    csv_str = """
    wl,n,k
    0.4,1.339,1.0e-9
    0.8,1.329,1.25e-7
    """
    tab_csv = parse_refractive_index_table(csv_str; format=:csv, x_unit=:um, skip_header=1)
    @test epsilon(tab_csv, 299792458.0 / 0.4e-6, 293.15) ≈ ComplexF64(1.339, 1e-9)^2

    # File loading roundtrip + :exp_plus_iwt option
    mktempdir() do dir
        p = joinpath(dir, "sample.txt")
        write(p, wb_str)
        tab_file = load_refractive_index_table(p; x_unit=:um, convention=:exp_plus_iwt)
        @test epsilon(tab_file, f_3um, 266.0) ≈ conj(epsilon(tab, f_3um, 266.0))
    end

    # UTF-8 BOM, quoted CSV fields, and Fortran D-exponents (OPAC/HITRAN style)
    opac_str = "\ufeff\"0.50\",\"1.313\",\"1.84D-09\"\r\n\"1.00\",\"1.302\",\"1.95d-06\"\r\n"
    tab_opac = parse_refractive_index_table(opac_str; format=:csv, x_unit=:um)
    @test epsilon(tab_opac, 299792458.0 / 0.5e-6, 293.15) ≈ ComplexF64(1.313, 1.84e-9)^2

    @test_throws ArgumentError parse_refractive_index_table(wb_str; format=:bad)
    @test_throws ArgumentError parse_refractive_index_table(wb_str; x_unit=:cm)
    @test_throws ArgumentError parse_refractive_index_table(wb_str; columns=(1, 2, 2))
    @test_throws ArgumentError parse_refractive_index_table("0.5 -1.31 0.2\n1.0 -1.30 0.3\n")
end
