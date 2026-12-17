module rsph_core.traits.particle;

import rsph_core.traits.physics_domain : isPhysicsDomain, isSPHDomain;
import rsph_core.traits.utils : hasSetterAndGetter;

enum isParticle(P) =
    is(P.PhysicsDomain) &&
    isPhysicsDomain!(P.PhysicsDomain) &&
    hasSetterAndGetter!(P, "position",     P.PhysicsDomain.Position) &&
    hasSetterAndGetter!(P, "velocity",     P.PhysicsDomain.Velocity) &&
    hasSetterAndGetter!(P, "acceleration", P.PhysicsDomain.Acceleration);

enum isSPHParticle(P) = isParticle!P &&
    isSPHDomain!(P.PhysicsDomain) &&
    hasSetterAndGetter!(P, "restMass",               P.PhysicsDomain.Mass) &&
    hasSetterAndGetter!(P, "restMassDensity",        P.PhysicsDomain.Density) &&
    hasSetterAndGetter!(P, "density",                P.PhysicsDomain.Density) &&
    hasSetterAndGetter!(P, "pressure",               P.PhysicsDomain.Pressure) &&
    hasSetterAndGetter!(P, "specificInternalEnergy", P.PhysicsDomain.SpecificInternalEnergy);
