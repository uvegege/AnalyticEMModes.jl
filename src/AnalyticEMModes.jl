module AnalyticEMModes

    using Bessels
    using MathieuWaveFunctions
    using SpheriCart
    using StaticArrays
    using SpheroidalWaveFunctions

    include("./common.jl")
    
    # Rectangular Coordinates
    include("./rectangularwg.jl") # Rectangular Waveguide
    include("./ReflectionModes/triangularwg.jl") # Triangular Waveguides

    # Cylindrical Coordinates:
    include("./circularwg.jl") # Circular Waveguide
    include("./coaxialwg.jl") # Coaxial Waveguide
    include("./radialwg.jl") # Radial Waveguide
    include("./wedgewg.jl") # Wedge Waveguide

    # Elliptic Coordinates
    include("./ellipticalwg.jl") 
    include("./elliptic_radialwg.jl")
    include("./confocal_elliptic_coaxwg.jl") # Confocal elliptic coaxial
    
    # Spherical Coordinates
    include("./spherical.jl")

    # Spheroidal Coordinated
    include("./spheroidal.jl")
    # Sort modes
    include("./sortmodes.jl")
    

    export wavenumber, phase_constant, attenuation_factor, propagation_constant
    export cutoff_frequency, mode_wavelength, mode_impedance
    
    export kc_rwg, te_rwg_fields, tm_rwg_fields, te_normalization_rwg, tm_normalization_rwg

    export kc_cwg, te_cwg_fields, tm_cwg_fields 
    export te_normalization_cwg, tm_normalization_cwg, metric_and_unit_cylindrical
    
    export kc_coax, te_coax_fields, tm_coax_fields, tem_coax_fields, te_normalization_coax
    export tm_normalization_coax, characteristic_coax_equation_te, characteristic_coax_equation_tm
    
    export kc_radial, phase_constant_radial, cutoff_frequency_radial
    export te_radial_fields, tm_radial_fields, te_zw, tm_zw, te_normalization_radial, tm_normalization_radial
    
    export kc_wedge, te_wedge_fields, tm_wedge_fields, te_normalization_wedge, tm_normalization_wedge
    
    export kc_ewg, te_ewg_fields, tm_ewg_fields
    export te_normalization_ewg, tm_normalization_ewg
    export cart2elliptic, metric_and_unit_elliptic, ce_m, se_m, Ce_m, Se_m
    export kt_elliptic_radial, phase_constant_elliptic_radial, cutoff_frequency_elliptic_radial
    export te_elliptic_radial_fields, tm_elliptic_radial_fields
    export te_normalization_elliptic_radial, tm_normalization_elliptic_radial, first_n_modes_elliptic_radial
    export EllipticCoax, ConfocalEllipticCoaxMode, kc_elliptic_coax
    export te_elliptic_coax_fields, tm_elliptic_coax_fields, tem_elliptic_coax_fields
    export te_normalization_elliptic_coax, tm_normalization_elliptic_coax, first_n_modes_elliptic_coax
    
    export first_n_modes_rwg, first_n_modes_cwg, first_n_modes_coax, first_n_modes_radial, first_n_modes_ewg
    export first_n_modes_equilateral, first_n_modes_right_isosceles, first_n_modes_half_equilateral
    export kc_equilateral, kc_right_isosceles, kc_half_equilateral
    export te_equilateral_fields, tm_equilateral_fields
    export te_right_isosceles_fields, tm_right_isosceles_fields
    export te_half_equilateral_fields, tm_half_equilateral_fields
    export te_normalization_equilateral, tm_normalization_equilateral
    export te_normalization_right_isosceles, tm_normalization_right_isosceles
    export te_normalization_half_equilateral, tm_normalization_half_equilateral

    export kc_sph, te_sph_fields_lmax, tm_sph_fields_lmax, tm_sph_fields, te_sph_fields, te_normalization_sph, tm_normalization_sph
    export first_n_modes_sph, spherical_to_cartesian_fields, to_svector
    export mn_vectors_sph, mn_sph_vectors_lmax, m_sph_vectors_lmax, n_sph_vectors_lmax
    export m_normalization_sph, n_normalization_sph, te_from_mn_sph, tm_from_mn_sph
    export sph2cart
    
    export kc_spheroidal
    export mn_spheroidal_vector, m_spheroidal_vector, n_spheroidal_vector
    export mn_spheroidal_vectors, m_spheroidal_vectors, n_spheroidal_vectors
    export mn_spheroidal_vectors_mnmax
    export ProlateSpheroidalBasis, OblateSpheroidalBasis, SpheroidalB
    export obl2cart, pro2cart, cart2pro, cart2obl, spheroidal_parameter
    export scale_factors_prolate, scale_factors_oblate
    export prolate_vector_to_cartesian, oblate_vector_to_cartesian
    export spheroidal_families
    
end
