module rsph_core.traits.model;

import rsph_core.traits.physics_domain : isPhysicsDomain, isSPHDomain;
import rsph_core.traits.utils : hasGetter;

enum isModel(M) =
    is(M.PhysicsDomain) &&
    isPhysicsDomain!(M.PhysicsDomain);

enum isSPHModel(M) =
    isModel!M &&
    isSPHDomain!(M.PhysicsDomain) &&
    hasGetter!(M, "h", M.PhysicsDomain.Length) &&
    __traits(compiles, (ref const M model) {
        alias D = M.PhysicsDomain;
        D.Displacement offset;
        D.Density density = D.Mass.init * model.kernel.value(offset, model.h);
        D.Pressure pressure = model.equationOfState.pressure(density, density, D.SpecificInternalEnergy.init);
        auto gradient = model.kernel.gradient(offset, model.h);
        D.Acceleration acceleration = gradient * (D.Mass.init * (pressure / density / density));
    });
