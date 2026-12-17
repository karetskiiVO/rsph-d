module rsph_core.traits.model;

import rsph_core.traits.physics_domain : isPhysicsDomain;

enum isModel(M) =
    is(M.PhysicsDomain) &&
    isPhysicsDomain!(M.PhysicsDomain);
    // TODO: kernel
