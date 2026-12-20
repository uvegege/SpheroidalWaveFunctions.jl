module SpheroidalWaveFunctions

    using LinearAlgebra: Tridiagonal, SymTridiagonal, eigen
    using Bessels: sphericalbesselj, sphericalbessely

    include("./common.jl")
    include("./characteristic_value.jl")
    include("./coefficients.jl")
    include("./angular_functions.jl")
    include("./radial_functions.jl")
    include("./radial_second.jl")
    include("./definitions.jl")
    include("./plan.jl")

    export SpheroidalPlan, prolate_plan, oblate_plan, legendre_coefficients!
    export angular, prolate_angular, oblate_angular
    export angular_leg, angular_ps, angular_ps_center, radial1, radial2, evaluate!

    export prolate_angular_leg, prolate_angular_ps, prolate_angular_ps_center
    export oblate_angular_leg, oblate_angular_ps, oblate_angular_ps_center
    export prolate_radial1
    export prolate_radial2
    export oblate_radial1
    export oblate_radial2

    export prolate_cv
    export oblate_cv

    export prolate_cv_seq
    export oblate_cv_seq

end